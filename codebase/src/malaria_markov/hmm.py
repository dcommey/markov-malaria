"""Univariate Gaussian hidden Markov model utilities.

The routine malaria dataset is count-valued and lacks population denominators.
The analysis script therefore fits HMMs to log monthly malaria counts, not to
incidence rates.
"""

from __future__ import annotations

import math
from dataclasses import dataclass


EPSILON = 1e-12
MIN_VARIANCE = 1e-5


@dataclass
class GaussianHMM:
    n_states: int
    start_probabilities: list[float]
    transition_matrix: list[list[float]]
    means: list[float]
    variances: list[float]
    log_likelihood: float
    iterations: int


def logsumexp(values: list[float]) -> float:
    maximum = max(values)
    if math.isinf(maximum):
        return maximum
    return maximum + math.log(sum(math.exp(value - maximum) for value in values))


def normalize(values: list[float]) -> list[float]:
    total = sum(values)
    if total <= 0:
        return [1 / len(values) for _ in values]
    return [max(value / total, EPSILON) for value in values]


def normal_logpdf(value: float, mean: float, variance: float) -> float:
    variance = max(variance, MIN_VARIANCE)
    return -0.5 * (math.log(2 * math.pi * variance) + ((value - mean) ** 2) / variance)


def quantile(values: list[float], q: float) -> float:
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    position = (len(ordered) - 1) * q
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[int(position)]
    fraction = position - lower
    return ordered[lower] + (ordered[upper] - ordered[lower]) * fraction


def model_parameter_count(n_states: int) -> int:
    # start probabilities + transition rows + Gaussian mean/variance per state
    return (n_states - 1) + n_states * (n_states - 1) + 2 * n_states


def _emission_log_probs(observations: list[float], model: GaussianHMM) -> list[list[float]]:
    return [
        [normal_logpdf(value, model.means[state], model.variances[state]) for state in range(model.n_states)]
        for value in observations
    ]


def _forward(observations: list[float], model: GaussianHMM) -> tuple[list[list[float]], float]:
    emissions = _emission_log_probs(observations, model)
    log_start = [math.log(max(probability, EPSILON)) for probability in model.start_probabilities]
    log_transition = [
        [math.log(max(probability, EPSILON)) for probability in row] for row in model.transition_matrix
    ]

    alpha = [[0.0 for _ in range(model.n_states)] for _ in observations]
    for state in range(model.n_states):
        alpha[0][state] = log_start[state] + emissions[0][state]

    for time in range(1, len(observations)):
        for state in range(model.n_states):
            alpha[time][state] = emissions[time][state] + logsumexp(
                [alpha[time - 1][previous] + log_transition[previous][state] for previous in range(model.n_states)]
            )

    return alpha, logsumexp(alpha[-1])


def _backward(observations: list[float], model: GaussianHMM) -> list[list[float]]:
    emissions = _emission_log_probs(observations, model)
    log_transition = [
        [math.log(max(probability, EPSILON)) for probability in row] for row in model.transition_matrix
    ]

    beta = [[0.0 for _ in range(model.n_states)] for _ in observations]
    for time in range(len(observations) - 2, -1, -1):
        for state in range(model.n_states):
            beta[time][state] = logsumexp(
                [
                    log_transition[state][next_state]
                    + emissions[time + 1][next_state]
                    + beta[time + 1][next_state]
                    for next_state in range(model.n_states)
                ]
            )
    return beta


def _initial_model(observations: list[float], n_states: int, persistence: float, variance_scale: float) -> GaussianHMM:
    means = [quantile(observations, (state + 0.5) / n_states) for state in range(n_states)]
    overall_mean = sum(observations) / len(observations)
    overall_variance = sum((value - overall_mean) ** 2 for value in observations) / len(observations)
    variance = max(overall_variance * variance_scale, MIN_VARIANCE)
    off_diagonal = (1 - persistence) / (n_states - 1) if n_states > 1 else 0.0
    transition_matrix = [
        [persistence if row == column else off_diagonal for column in range(n_states)] for row in range(n_states)
    ]
    return GaussianHMM(
        n_states=n_states,
        start_probabilities=[1 / n_states for _ in range(n_states)],
        transition_matrix=transition_matrix,
        means=means,
        variances=[variance for _ in range(n_states)],
        log_likelihood=float("-inf"),
        iterations=0,
    )


def _expectation(
    observations: list[float],
    model: GaussianHMM,
) -> tuple[list[list[float]], list[list[float]], float]:
    alpha, log_likelihood = _forward(observations, model)
    beta = _backward(observations, model)
    emissions = _emission_log_probs(observations, model)
    log_transition = [
        [math.log(max(probability, EPSILON)) for probability in row] for row in model.transition_matrix
    ]

    gamma = []
    for time in range(len(observations)):
        row = [
            math.exp(alpha[time][state] + beta[time][state] - log_likelihood)
            for state in range(model.n_states)
        ]
        gamma.append(normalize(row))

    transition_expectations = [[0.0 for _ in range(model.n_states)] for _ in range(model.n_states)]
    for time in range(len(observations) - 1):
        for state in range(model.n_states):
            for next_state in range(model.n_states):
                transition_expectations[state][next_state] += math.exp(
                    alpha[time][state]
                    + log_transition[state][next_state]
                    + emissions[time + 1][next_state]
                    + beta[time + 1][next_state]
                    - log_likelihood
                )

    return gamma, transition_expectations, log_likelihood


def _maximization(observations: list[float], model: GaussianHMM, gamma: list[list[float]], transition_expectations: list[list[float]]) -> GaussianHMM:
    start_probabilities = normalize([gamma[0][state] + EPSILON for state in range(model.n_states)])
    transition_matrix = [
        normalize([transition_expectations[state][next_state] + EPSILON for next_state in range(model.n_states)])
        for state in range(model.n_states)
    ]

    means = []
    variances = []
    for state in range(model.n_states):
        weight = sum(gamma[time][state] for time in range(len(observations)))
        if weight <= EPSILON:
            means.append(model.means[state])
            variances.append(model.variances[state])
            continue
        mean = sum(gamma[time][state] * observations[time] for time in range(len(observations))) / weight
        variance = sum(
            gamma[time][state] * (observations[time] - mean) ** 2 for time in range(len(observations))
        ) / weight
        means.append(mean)
        variances.append(max(variance, MIN_VARIANCE))

    return GaussianHMM(
        n_states=model.n_states,
        start_probabilities=start_probabilities,
        transition_matrix=transition_matrix,
        means=means,
        variances=variances,
        log_likelihood=model.log_likelihood,
        iterations=model.iterations,
    )


def _sort_states(model: GaussianHMM) -> GaussianHMM:
    order = sorted(range(model.n_states), key=lambda state: model.means[state])
    reverse = {old: new for new, old in enumerate(order)}
    transition_matrix = [[0.0 for _ in range(model.n_states)] for _ in range(model.n_states)]
    for old_row in range(model.n_states):
        for old_column in range(model.n_states):
            transition_matrix[reverse[old_row]][reverse[old_column]] = model.transition_matrix[old_row][old_column]

    return GaussianHMM(
        n_states=model.n_states,
        start_probabilities=[model.start_probabilities[state] for state in order],
        transition_matrix=transition_matrix,
        means=[model.means[state] for state in order],
        variances=[model.variances[state] for state in order],
        log_likelihood=model.log_likelihood,
        iterations=model.iterations,
    )


def fit_gaussian_hmm(
    observations: list[float],
    n_states: int,
    max_iterations: int = 250,
    tolerance: float = 1e-7,
) -> GaussianHMM:
    if len(observations) < n_states * 3:
        raise ValueError("not enough observations for requested number of states")

    best_model: GaussianHMM | None = None
    for persistence in [0.55, 0.7, 0.85, 0.93]:
        for variance_scale in [0.5, 1.0, 2.0]:
            model = _initial_model(observations, n_states, persistence, variance_scale)
            previous_log_likelihood = float("-inf")
            for iteration in range(1, max_iterations + 1):
                gamma, transition_expectations, log_likelihood = _expectation(observations, model)
                model = _maximization(observations, model, gamma, transition_expectations)
                model.log_likelihood = log_likelihood
                model.iterations = iteration
                if abs(log_likelihood - previous_log_likelihood) < tolerance:
                    break
                previous_log_likelihood = log_likelihood

            _, final_log_likelihood = _forward(observations, model)
            model.log_likelihood = final_log_likelihood
            if best_model is None or model.log_likelihood > best_model.log_likelihood:
                best_model = model

    if best_model is None:
        raise RuntimeError("HMM fitting failed")
    return _sort_states(best_model)


def posterior_probabilities(observations: list[float], model: GaussianHMM) -> list[list[float]]:
    gamma, _transition_expectations, _log_likelihood = _expectation(observations, model)
    return gamma


def viterbi(observations: list[float], model: GaussianHMM) -> list[int]:
    emissions = _emission_log_probs(observations, model)
    log_start = [math.log(max(probability, EPSILON)) for probability in model.start_probabilities]
    log_transition = [
        [math.log(max(probability, EPSILON)) for probability in row] for row in model.transition_matrix
    ]

    scores = [[float("-inf") for _ in range(model.n_states)] for _ in observations]
    backpointers = [[0 for _ in range(model.n_states)] for _ in observations]
    for state in range(model.n_states):
        scores[0][state] = log_start[state] + emissions[0][state]

    for time in range(1, len(observations)):
        for state in range(model.n_states):
            candidates = [
                scores[time - 1][previous] + log_transition[previous][state]
                for previous in range(model.n_states)
            ]
            previous_state = max(range(model.n_states), key=lambda index: candidates[index])
            scores[time][state] = candidates[previous_state] + emissions[time][state]
            backpointers[time][state] = previous_state

    states = [0 for _ in observations]
    states[-1] = max(range(model.n_states), key=lambda state: scores[-1][state])
    for time in range(len(observations) - 2, -1, -1):
        states[time] = backpointers[time + 1][states[time + 1]]
    return states

import numpy as np
from numba import njit

from .hp_core import hp_rhs, hp_jacobian, rk4_step


# Seven diffusive migration configurations

MIGRATION_NAMES = (
    "x", "y", "z", "xy", "xz", "yz", "xyz"
)

MIGRATION_MASKS = {
    "x":   (1.0, 0.0, 0.0),
    "y":   (0.0, 1.0, 0.0),
    "z":   (0.0, 0.0, 1.0),
    "xy":  (1.0, 1.0, 0.0),
    "xz":  (1.0, 0.0, 1.0),
    "yz":  (0.0, 1.0, 1.0),
    "xyz": (1.0, 1.0, 1.0),
}


# Transverse variational matrix

@njit(cache=True)
def _variational_matrix(state, parameters, r, mask):

    matrix = hp_jacobian(state, parameters).copy()

    for i in range(3):
        matrix[i, i] -= r * mask[i]

    return matrix


def variational_matrix(state, parameters, r, migration):

    if migration not in MIGRATION_MASKS:
        raise ValueError(f"Unknown migration: {migration}")

    state = np.asarray(state, dtype=np.float64)
    parameters = np.asarray(parameters, dtype=np.float64)

    if state.shape != (3,) or parameters.shape != (6,):
        raise ValueError("Expected state (3,) and parameters (6,)")

    if not np.isfinite(r) or r < 0.0:
        raise ValueError("r must be finite and nonnegative")

    mask = np.asarray(
        MIGRATION_MASKS[migration],
        dtype=np.float64
    )

    return _variational_matrix(
        state, parameters, float(r), mask
    )

# Transformed tangent dynamics

@njit(cache=True)
def _transformed_tangent_rhs(
    jacobian,
    transformed_matrix,
    r,
    mask,
    tau
):

    B = np.empty((3, 3))

    for i in range(3):
        for j in range(3):

            B[i, j] = (
                jacobian[i, j]
                * np.exp(
                    r * (mask[i] - mask[j]) * tau
                )
            )

    return B @ transformed_matrix


# Shared RK4 step with exact diffusive damping

@njit(cache=True)
def rk4_msf_batch_if_step(
    state,
    tangent_matrices,
    parameters,
    dt,
    r_values,
    masks
):

    # Reference trajectory

    f1 = hp_rhs(state, parameters)

    state2 = state + 0.5 * dt * f1
    f2 = hp_rhs(state2, parameters)

    state3 = state + 0.5 * dt * f2
    f3 = hp_rhs(state3, parameters)

    state4 = state + dt * f3
    f4 = hp_rhs(state4, parameters)

    # Jacobian at each RK4 stage

    J1 = hp_jacobian(state, parameters)
    J2 = hp_jacobian(state2, parameters)
    J3 = hp_jacobian(state3, parameters)
    J4 = hp_jacobian(state4, parameters)

    # Update the reference trajectory

    new_state = state + (dt / 6.0) * (
        f1 + 2.0 * f2 + 2.0 * f3 + f4
    )

    # Update all tangent matrices

    new_matrices = np.empty_like(tangent_matrices)

    for k in range(len(r_values)):

        U = tangent_matrices[k]

        r = r_values[k]
        mask = masks[k]

        # Transformed RK4 stages

        k1 = _transformed_tangent_rhs(
            J1, U, r, mask, 0.0
        )

        k2 = _transformed_tangent_rhs(
            J2,
            U + 0.5 * dt * k1,
            r,
            mask,
            0.5 * dt
        )

        k3 = _transformed_tangent_rhs(
            J3,
            U + 0.5 * dt * k2,
            r,
            mask,
            0.5 * dt
        )

        k4 = _transformed_tangent_rhs(
            J4,
            U + dt * k3,
            r,
            mask,
            dt
        )

        # Update the transformed matrix

        new_U = U + (dt / 6.0) * (
            k1 + 2.0 * k2 + 2.0 * k3 + k4
        )

        # Apply exact diffusive damping

        for i in range(3):

            new_U[i, :] *= np.exp(
                -r * mask[i] * dt
            )

        new_matrices[k] = new_U

    return new_state, new_matrices

# QR orthonormalization for all variational systems

@njit(cache=True)
def qr_msf_batch(tangent_matrices):

    n_cases = tangent_matrices.shape[0]

    q_matrices = np.empty_like(tangent_matrices)

    log_growth = np.empty((n_cases, 3))

    for k in range(n_cases):

        Q, R = np.linalg.qr(tangent_matrices[k])

        for j in range(3):

            diagonal = R[j, j]

            if (
                not np.isfinite(diagonal)
                or diagonal == 0.0
            ):
                raise ValueError(
                    "QR failed: zero or nonfinite growth"
                )

            if diagonal < 0.0:

                Q[:, j] = -Q[:, j]
                R[j, :] = -R[j, :]

            log_growth[k, j] = np.log(R[j, j])

        q_matrices[k] = Q

    return q_matrices, log_growth

# Lyapunov exponents in consecutive blocks

@njit(cache=True)
def _msf_lyapunov_blocks(
    parameters, initial_state, r_values, masks,
    dt, n_transient, n_alignment_qr,
    n_blocks, n_qr_per_block, n_steps_per_qr,
    block_time
):

    state = initial_state.copy()

    # Remove the transient

    for _ in range(n_transient):
        state = rk4_step(state, parameters, dt)

    n_cases = len(r_values)

    U = np.empty((n_cases, 3, 3), dtype=np.float64)

    for k in range(n_cases):
        U[k] = np.eye(3)

    # Align tangent directions

    for _ in range(n_alignment_qr):

        for _ in range(n_steps_per_qr):

            state, U = rk4_msf_batch_if_step(
                state, U, parameters, dt, r_values, masks
            )

        U, _ = qr_msf_batch(U)

    # Accumulate Lyapunov exponents

    blocks = np.empty(
        (n_blocks, n_cases, 3),
        dtype=np.float64
    )

    for block in range(n_blocks):

        log_total = np.zeros(
            (n_cases, 3),
            dtype=np.float64
        )

        for _ in range(n_qr_per_block):

            for _ in range(n_steps_per_qr):

                state, U = rk4_msf_batch_if_step(
                    state, U, parameters, dt, r_values, masks
                )

            U, log_growth = qr_msf_batch(U)

            log_total += log_growth

        blocks[block] = log_total / block_time

    return blocks, state


# Validate the integration settings

def msf_lyapunov_blocks(
    parameters, initial_state, r_values, masks,
    dt, transient_time, alignment_time, average_time,
    renormalization_time, block_time
):

    parameters = np.asarray(parameters, dtype=np.float64)
    initial_state = np.asarray(initial_state, dtype=np.float64)
    r_values = np.asarray(r_values, dtype=np.float64)
    masks = np.asarray(masks, dtype=np.float64)

    if parameters.shape != (6,) or initial_state.shape != (3,):
        raise ValueError(
            "Expected parameters (6,) and initial_state (3,)"
        )

    if r_values.ndim != 1 or r_values.size == 0:
        raise ValueError("r_values must be a nonempty 1D array")

    if masks.shape != (r_values.size, 3):
        raise ValueError(
            "Expected masks shape (len(r_values), 3)"
        )

    if not all(np.isfinite(a).all() for a in (
        parameters, initial_state, r_values, masks
    )):
        raise ValueError("All inputs must be finite")

    if np.any(r_values < 0) or np.any((masks != 0) & (masks != 1)):
        raise ValueError(
            "r_values must be nonnegative and masks must be binary"
        )

    def integer_ratio(
        numerator, denominator, label, allow_zero=False
    ):

        if not np.isfinite(numerator) or not np.isfinite(denominator):
            raise ValueError(f"Nonfinite timing in {label}")

        if (
            denominator <= 0
            or numerator < 0
            or (numerator == 0 and not allow_zero)
        ):
            raise ValueError(f"Invalid timing in {label}")

        value = numerator / denominator
        rounded = round(value)

        if not np.isclose(
            value, rounded, rtol=1e-10, atol=1e-10
        ):
            raise ValueError(
                f"{label} must be an integer number of intervals"
            )

        return int(rounded)

    n_steps_per_qr = integer_ratio(
        renormalization_time,
        dt,
        "renormalization_time / dt"
    )

    n_transient = integer_ratio(
        transient_time,
        dt,
        "transient_time / dt",
        allow_zero=True
    )

    n_alignment_qr = integer_ratio(
        alignment_time,
        renormalization_time,
        "alignment_time / renormalization_time",
        allow_zero=True
    )

    n_blocks = integer_ratio(
        average_time,
        block_time,
        "average_time / block_time"
    )

    n_qr_per_block = integer_ratio(
        block_time,
        renormalization_time,
        "block_time / renormalization_time"
    )

    if n_blocks < 2:
        raise ValueError(
            "At least two averaging blocks are required"
        )

    return _msf_lyapunov_blocks(
        np.ascontiguousarray(parameters),
        np.ascontiguousarray(initial_state),
        np.ascontiguousarray(r_values),
        np.ascontiguousarray(masks),
        float(dt),
        n_transient,
        n_alignment_qr,
        n_blocks,
        n_qr_per_block,
        n_steps_per_qr,
        float(block_time)
    )

# Statistics and stationarity diagnostics

def msf_block_statistics(block_exponents):

    from scipy.stats import t as student_t

    blocks = np.asarray(block_exponents, dtype=np.float64)

    if blocks.ndim != 3 or blocks.shape[2] != 3:
        raise ValueError(
            "Expected shape (n_blocks, n_cases, 3)"
        )

    if len(blocks) < 16:
        raise ValueError("At least 16 blocks are required")

    if not np.all(np.isfinite(blocks)):
        raise ValueError("Block exponents must be finite")

    # Standard error for grouped blocks

    def grouped_standard_error(values, scale):

        n_groups = len(values) // scale

        if n_groups < 8:
            return None

        grouped = values[:n_groups * scale].reshape(
            n_groups, scale, values.shape[1], 3
        ).mean(axis=1)

        standard_error = (
            np.std(grouped, axis=0, ddof=1)
            / np.sqrt(n_groups)
        )

        return standard_error, n_groups

    # Mean Lyapunov spectrum

    spectrum = np.mean(blocks, axis=0)

    # Approximate 95% confidence half-widths

    error_estimates = []

    for scale in (1, 2, 4):

        result = grouped_standard_error(blocks, scale)

        if result is None:
            continue

        standard_error, n_groups = result

        half_width = (
            student_t.ppf(0.975, n_groups - 1)
            * standard_error
        )

        error_estimates.append(half_width)

    errors = np.maximum.reduce(error_estimates)

    # Compare the two halves

    half = len(blocks) // 2

    first = blocks[:half]
    second = blocks[half:]

    first_mean = np.mean(first, axis=0)
    second_mean = np.mean(second, axis=0)

    drift = second_mean - first_mean

    # Uncertainty of the difference between halves

    difference_thresholds = []

    for scale in (1, 2, 4):

        result1 = grouped_standard_error(first, scale)
        result2 = grouped_standard_error(second, scale)

        if result1 is None or result2 is None:
            continue

        se1, n1 = result1
        se2, n2 = result2

        critical = student_t.ppf(
            0.975,
            min(n1, n2) - 1
        )

        threshold = critical * np.sqrt(
            se1**2 + se2**2
        )

        difference_thresholds.append(threshold)

    drift_threshold = np.maximum.reduce(
        difference_thresholds
    )

    drift_flag = np.abs(drift) > drift_threshold

    return {
        "spectrum": spectrum,
        "errors": errors,
        "first_half": first_mean,
        "second_half": second_mean,
        "drift": drift,
        "drift_threshold": drift_threshold,
        "drift_flag": drift_flag
    }
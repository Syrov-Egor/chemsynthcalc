import gc

import numpy as np
import numpy.typing as npt


class BalancingAlgorithms:
    """
    A collection of functions for balancing chemical reactions

    Currently implemented: Thorne algorithm (see
    [_inv_algorithm][chemsynthcalc.balancing_algos.BalancingAlgorithms._inv_algorithm] method for details),
    Risteski general pseudo-inverse algorithm (see
    [_gpinv_algorithm][chemsynthcalc.balancing_algos.BalancingAlgorithms._gpinv_algorithm] method for details),
    Risteski partial pseudo-inverse algorithm (see
    [_ppinv_algorithm][chemsynthcalc.balancing_algos.BalancingAlgorithms._ppinv_algorithm] method for details),
    and naive combinational search algorithm (see
    [_comb_algorithm][chemsynthcalc.balancing_algos.BalancingAlgorithms._comb_algorithm] method for details).

    Parameters:
        matrix (npt.NDArray[np.float64]): Reaction matrix
        separator_pos (int): Position of the reaction separator (usually the separator is "=")
        tolerance (float): Absolute tolerance used for ranks, pseudoinverses \
        and balance checks (1e-12 by default)

    Attributes:
        reactant_matrix (npt.NDArray[np.float64]): A matrix of the left part of the equation
        product_matrix (npt.NDArray[np.float64]): A matrix of the right part of the equation
    """

    def __init__(
        self,
        matrix: npt.NDArray[np.float64],
        separator_pos: int,
        tolerance: float = 1e-12,
    ) -> None:
        self.separator_pos = separator_pos
        self.reaction_matrix: npt.NDArray[np.float64] = np.asarray(
            matrix, dtype=np.float64
        )
        self.tolerance = tolerance
        self.reactant_matrix: npt.NDArray[np.float64] = self.reaction_matrix[
            :, : self.separator_pos
        ]
        self.product_matrix: npt.NDArray[np.float64] = self.reaction_matrix[
            :, self.separator_pos :
        ]

    def _matrix_rank(
        self,
        matrix: npt.NDArray[np.float64],
        tolerance: float | None = None,
    ) -> int:
        """Return the numerical rank of a matrix.

        The rank is the number of singular values greater than ``tolerance``,
        which is the same criterion used by the Go implementation.
        """
        if matrix.size == 0:
            return 0
        singular_values = np.linalg.svd(matrix, compute_uv=False)
        tol = self.tolerance if tolerance is None else tolerance
        return int(np.count_nonzero(singular_values > tol))

    def _rank_and_nullity(
        self, matrix: npt.NDArray[np.float64]
    ) -> tuple[int, int]:
        """Return ``(rank, nullity)`` of a matrix, where nullity is columns - rank."""
        rank = self._matrix_rank(matrix)
        return rank, matrix.shape[1] - rank

    def _pivot_rows_and_free_columns(
        self,
        matrix: npt.NDArray[np.float64],
        rank: int,
    ) -> tuple[npt.NDArray[np.int_], npt.NDArray[np.int_]]:
        """Find independent original rows and the free columns of a matrix.

        A left-to-right Gaussian elimination with partial pivoting is run on a
        copy of ``matrix``. The returned row indices refer to the ORIGINAL
        rows that were used as pivots; they are linearly independent and span
        the row space. The returned column indices are the columns without a
        pivot, i.e. the free columns used to build the unit rows of the
        augmented matrix.

        Raises:
            ValueError: if the number of pivots differs from ``rank``.
        """
        rows, cols = matrix.shape
        work = np.array(matrix, dtype=np.float64, copy=True)

        max_abs = float(np.max(np.abs(work))) if work.size else 0.0
        eps = self.tolerance * max(1.0, max_abs)

        original_rows = np.arange(rows)
        is_pivot = np.zeros(cols, dtype=bool)

        pivot_row = 0
        for col in range(cols):
            if pivot_row >= rows:
                break

            column = np.abs(work[pivot_row:, col])
            best = pivot_row + int(np.argmax(column))
            if abs(work[best, col]) <= eps:
                continue

            if best != pivot_row:
                work[[pivot_row, best]] = work[[best, pivot_row]]
                original_rows[[pivot_row, best]] = original_rows[[best, pivot_row]]

            pivot = work[pivot_row, col]
            factors = work[pivot_row + 1 :, col] / pivot
            work[pivot_row + 1 :, col:] -= (
                factors[:, None] * work[pivot_row, col:]
            )

            is_pivot[col] = True
            pivot_row += 1

        if pivot_row != rank:
            raise ValueError(
                f"could not find {rank} pivot rows (found {pivot_row})"
            )

        return np.sort(original_rows[:pivot_row]), np.flatnonzero(~is_pivot)

    def _augmented_inverse_basis(
        self,
        rows: npt.NDArray[np.float64],
        free_columns: npt.NDArray[np.int_],
    ) -> npt.NDArray[np.float64]:
        """Read a null-space basis from the inverse of an augmented matrix.

        ``rows`` (rank x n) is stacked on top of the unit rows of the free
        columns. The resulting n x n matrix is inverted and its last n-rank
        columns form a basis of the null space of ``rows``.
        """
        rank, n = rows.shape
        augmented = np.zeros((n, n), dtype=np.float64)
        augmented[:rank, :] = rows

        for offset, free_column in enumerate(free_columns):
            augmented[rank + offset, free_column] = 1.0

        inverse = np.linalg.inv(augmented)
        return inverse[:, rank:]

    def _null_basis_is_accurate(
        self, basis: npt.NDArray[np.float64]
    ) -> bool:
        """Check that every column of ``basis`` is in the null space of A.

        A component-wise residual test handles ordinary rounding noise, while
        a norm-wise floor tolerates entries that are a rounding residue of an
        exact zero. The constants mirror the exact-route verification used by
        the Go implementation.
        """
        if basis.size == 0:
            return True

        abs_basis = np.abs(basis)
        x_max = abs_basis.max(axis=0)
        residual = np.abs(self.reaction_matrix @ basis)
        scale = np.abs(self.reaction_matrix) @ abs_basis
        row_abs = np.abs(self.reaction_matrix).sum(axis=1, keepdims=True)

        return bool(
            np.all(
                residual <= 1e-10 * scale + 1e-13 * row_abs * x_max
            )
        )

    def _null_space_by_inversion(
        self, rank: int, nullity: int
    ) -> npt.NDArray[np.float64] | None:
        """Compute a null-space basis with Thorne's matrix-inversion trick.

        The matrix that gets inverted is built from the ORIGINAL rows of the
        reaction matrix (plus unit rows in the free columns). This keeps the
        calculation exact for integer matrices: using an orthonormal SVD basis
        instead loses digits for ill-conditioned matrices such as
        ``H + O2 = H1000001O2``.

        An SVD row-space basis is only used as a fallback if the exact route
        fails or produces an inaccurate basis. A wrong basis is never returned
        silently.

        Args:
            rank: Rank of the reaction matrix.
            nullity: Number of columns minus rank.

        Returns:
            An ``n x nullity`` array whose columns form a basis of the null
            space, or ``None`` when the nullity is zero.

        Raises:
            ValueError: if no accurate null-space basis can be computed.
        """
        row_count, column_count = self.reaction_matrix.shape
        if row_count == 0 or column_count == 0:
            raise ValueError("empty reaction matrix")

        if nullity == 0:
            return None

        if rank == 0:
            # The zero matrix: every unit vector is a null vector.
            return np.eye(column_count, dtype=np.float64)

        exact_error: Exception | None = None

        # 1. Exact route: independent ORIGINAL rows.
        try:
            pivot_rows, free_columns = self._pivot_rows_and_free_columns(
                self.reaction_matrix, rank
            )
            if free_columns.size != nullity:
                raise ValueError(
                    "rank/pivot mismatch: expected "
                    f"{nullity} free columns, found {free_columns.size}"
                )

            rows = self.reaction_matrix[pivot_rows, :]
            basis = self._augmented_inverse_basis(rows, free_columns)
            if not self._null_basis_is_accurate(basis):
                raise ValueError("inaccurate null space")
            return basis
        except (ValueError, np.linalg.LinAlgError) as exc:
            exact_error = exc

        # 2. Fallback: orthonormal basis of the row space (first rank rows of Vt).
        try:
            _, _, vt = np.linalg.svd(self.reaction_matrix, full_matrices=False)
            if rank > vt.shape[0]:
                raise ValueError("rank exceeds the dimension of the row space")
            row_space = vt[:rank, :]

            _, free_columns = self._pivot_rows_and_free_columns(row_space, rank)
            if free_columns.size != nullity:
                raise ValueError(
                    "rank/pivot mismatch: expected "
                    f"{nullity} free columns, found {free_columns.size}"
                )

            basis = self._augmented_inverse_basis(row_space, free_columns)
            if self._null_basis_is_accurate(basis):
                return basis
        except (ValueError, np.linalg.LinAlgError) as exc:
            exact_error = exc

        raise ValueError(
            "could not compute an accurate null space "
            "(the reaction matrix is numerically ill-conditioned)"
        ) from exact_error

    def _zero_noise(
        self, values: npt.NDArray[np.float64]
    ) -> npt.NDArray[np.float64]:
        """Set negligible entries (projection residues) to a clean zero."""
        result = np.asarray(values, dtype=np.float64).copy()
        if result.size == 0:
            return result

        max_abs = float(np.max(np.abs(result)))
        eps = self.tolerance * max(1.0, max_abs)
        result[np.abs(result) <= eps] = 0.0
        return result

    def _pseudoinverse_with_rank(
        self,
        matrix: npt.NDArray[np.float64],
        rank: int,
    ) -> npt.NDArray[np.float64]:
        """Moore-Penrose pseudoinverse from a truncated SVD of given rank.

        A zero rank (in particular for a zero matrix) gives the zero matrix,
        which is the correct Moore-Penrose pseudoinverse. Only the first
        ``rank`` singular values are kept, mirroring the truncated
        pseudoinverse used by the reference implementation.
        """
        rows, cols = matrix.shape
        if rank < 1:
            return np.zeros((cols, rows), dtype=np.float64)

        u, singular_values, vt = np.linalg.svd(matrix, full_matrices=False)
        keep = min(rank, singular_values.size)
        if keep == 0 or singular_values[keep - 1] <= self.tolerance:
            # Never divide by a singular value that the rank criterion
            # considers zero; fall back to the numerically non-zero ones.
            keep = int(np.count_nonzero(singular_values > self.tolerance))
        if keep == 0:
            return np.zeros((cols, rows), dtype=np.float64)

        return (vt[:keep, :].T / singular_values[:keep]) @ u[:, :keep].T

    def _inv_algorithm(
        self,
        rank: int | None = None,
        nullity: int | None = None,
    ) -> npt.NDArray[np.float64]:
        """Matrix inverse algorithm for reaction balancing.

        A reaction matrix inverse algorithm proposed by
        [Thorne](https://arxiv.org/abs/1110.4321). The calculation is based on
        the nullity, or dimensionality, of the matrix.

        The algorithm follows the article:

        1) Compute the rank and the nullity of the reaction matrix (the number
        of compounds minus the rank).

        2) Pick independent original rows of the matrix and find the free
        columns with a left-to-right Gaussian elimination.

        3) Stack those rows on top of the unit rows of the free columns, making
        a square invertible matrix.

        4) Invert it and take the last ``nullity`` columns. They form a basis of
        the null space of the reaction matrix.

        For nullity 1 the single null vector is the unique solution up to
        scale. It is oriented so that reactants are positive, checked (every
        compound must participate, and reactants and products must have
        opposite signs), and divided by its smallest magnitude. Rounding to
        integers is left to the balancer.

        Nullity 0 means that no balanced equation exists; nullity 2 or more
        means that there are infinitely many independent balanced equations,
        so there is no single answer. Both cases raise ``ValueError``. The
        basis itself remains available through ``_null_space_by_inversion``.

        Args:
            rank: Rank of the reaction matrix. Computed when omitted.
            nullity: Number of columns minus rank. Computed when omitted.

        Returns:
            A 1D NumPy array of calculated coefficients.

        Raises:
            ValueError: if the reaction is not uniquely balanceable or if the
                unique vector is not a valid reaction vector.
        """
        _, column_count = self.reaction_matrix.shape
        if rank is None or nullity is None:
            rank, nullity = self._rank_and_nullity(self.reaction_matrix)

        if self.separator_pos <= 0 or self.separator_pos >= column_count:
            raise ValueError(
                "reaction needs at least one reactant and one product"
            )
        if nullity == 0:
            raise ValueError("the reaction cannot be balanced (nullity 0)")
        if nullity > 1:
            raise ValueError(
                f"the reaction has nullity {nullity}: it has infinitely many "
                "independent balanced equations, not a single one"
            )

        basis = self._null_space_by_inversion(rank, nullity)
        if basis is None:
            raise ValueError("the reaction cannot be balanced (nullity 0)")

        vector = np.array(basis[:, 0], dtype=np.float64, copy=True)
        eps = self.tolerance * float(np.max(np.abs(vector)))

        # Orient the vector so that the reactants come out positive.
        if vector[0] < 0:
            vector = -vector

        for index, value in enumerate(vector):
            if abs(value) <= eps:
                raise ValueError(
                    f"compound #{index} does not take part in the only "
                    "balanced equation"
                )
            if index < self.separator_pos and value < 0:
                raise ValueError(
                    f"compound #{index} (reactant) has the wrong sign: it "
                    "belongs on the product side"
                )
            if index >= self.separator_pos and value > 0:
                raise ValueError(
                    f"compound #{index} (product) has the wrong sign: it "
                    "belongs on the reactant side"
                )

        coefficients = np.abs(vector)
        return coefficients / float(coefficients.min())

    def _gpinv_algorithm(
        self,
        rank: int | None = None,
        nullity: int | None = None,
    ) -> npt.NDArray[np.float64]:
        """Matrix general pseudoinverse algorithm for reaction balancing.

        A reaction matrix pseudoinverse algorithm proposed by
        [Risteski](http://koreascience.or.kr/article/JAKO201314358624990.page).
        The algorithm can be described in steps:

        1) Stack the reactant matrix and the negative product matrix, so that
        the balanced coefficients are exactly the solutions of ``A @ x = 0``.

        2) Calculate the Moore-Penrose pseudoinverse ``A+`` of this matrix.

        3) Calculate the coefficients by the general solution of a homogeneous
        system: ``x = (I - A+ A) a``, where ``I`` is the identity matrix,
        ``A+`` is the MP inverse, ``A`` is the matrix and ``a`` is an arbitrary
        vector (in this case, a vector of ones).

        ``(I - A+ A)`` is the orthogonal projector onto the null space of
        ``A``, so the result is the projection of the vector of ones onto the
        set of balanced solutions. For nullity 0 there is only the trivial
        solution, which is reported as an error. For nullity 1 the projection
        is a positive multiple of the unique balanced vector when the reaction
        is feasible as written. For nullity 2 or more the result is only one
        of infinitely many solutions, so the caller has to validate it.

        Args:
            rank: Rank of the reaction matrix. Computed when omitted.
            nullity: Number of columns minus rank. Computed when omitted.

        Returns:
            A 1D NumPy array of calculated coefficients.

        Raises:
            ValueError: if the reaction matrix contains no atoms or the
                reaction cannot be balanced (nullity 0).
        """
        _, cols = self.reaction_matrix.shape
        if rank is None or nullity is None:
            rank, nullity = self._rank_and_nullity(self.reaction_matrix)

        matrix = np.array(self.reaction_matrix, dtype=np.float64, copy=True)
        matrix[:, self.separator_pos :] *= -1.0

        if rank == 0:
            raise ValueError("the reaction matrix contains no atoms")
        if nullity == 0:
            raise ValueError("the reaction cannot be balanced (nullity 0)")

        inverse = self._pseudoinverse_with_rank(matrix, rank)
        coefficients = (np.eye(cols) - inverse @ matrix) @ np.ones(cols)
        return self._zero_noise(coefficients)

    def _ppinv_algorithm(
        self,
        rank: int | None = None,
        nullity: int | None = None,
        reactant_rank: int | None = None,
    ) -> npt.NDArray[np.float64]:
        """Matrix partial pseudoinverse algorithm for reaction balancing.

        A reaction matrix pseudoinverse algorithm also proposed by
        [Risteski](https://www.koreascience.or.kr/article/JAKO200802727293429.page).
        The method is founded on the solution of a Diophantine matrix equation
        by using a Moore-Penrose pseudoinverse matrix.

        The algorithm can be described in steps:

        1) Take the Moore-Penrose pseudoinverse ``A+`` of the reactant matrix.

        2) Create a ``G`` matrix in the form of ``(I - A A+) B``, where ``I``
        is the identity matrix, ``A`` is the reactant matrix, ``A+`` is the MP
        pseudoinverse of ``A`` and ``B`` is the product matrix.

        3) Then, the vector ``y`` (coefficients of products) is equal to
        ``(I - G+ G) u``.

        4) Vector ``x`` (coefficients of reactants) is equal to
        ``A+ B y + (I - A+ A) v``, where ``u`` and ``v`` are columns of ones.

        ``G = 0`` is a normal case (it happens whenever every product column
        lies in the column space of ``A``, for example when ``A`` has full row
        rank, as in ``H2 + O2 = H2O``), and then ``G+ = 0`` and ``y = u``.
        The pseudoinverse of a zero matrix is therefore the zero matrix and not
        an error.

        For nullity 2 or more the result is only one particular solution, so
        the caller has to validate it. Note that the term ``(I - A+ A) v`` is
        an arbitrary element of the null space of ``A`` (reactants that are
        dependent on each other), so when that space is not trivial the result
        can have wrong signs.

        Args:
            rank: Rank of the reaction matrix. Computed when omitted.
            nullity: Number of columns minus rank. Computed when omitted.
            reactant_rank: Rank of the reactant matrix. Computed when omitted.

        Returns:
            A 1D NumPy array of calculated coefficients.

        Raises:
            ValueError: if the reaction cannot be balanced (nullity 0) or if
                an intermediate rank is invalid.
        """
        rows, _ = self.reaction_matrix.shape
        _, reactant_cols = self.reactant_matrix.shape
        _, product_cols = self.product_matrix.shape

        if rank is None or nullity is None:
            rank, nullity = self._rank_and_nullity(self.reaction_matrix)
        if reactant_rank is None:
            reactant_rank = self._matrix_rank(self.reactant_matrix)

        if nullity == 0:
            raise ValueError("the reaction cannot be balanced (nullity 0)")

        mp_inverse = self._pseudoinverse_with_rank(
            self.reactant_matrix, reactant_rank
        )
        g_matrix = (
            np.eye(rows) - self.reactant_matrix @ mp_inverse
        ) @ self.product_matrix

        g_rank = rank - reactant_rank
        if g_rank < 0 or g_rank > min(rows, product_cols):
            raise ValueError(f"invalid rank of the G matrix: {g_rank}")

        g_pinv = self._pseudoinverse_with_rank(g_matrix, g_rank)
        y_multiply = np.eye(product_cols) - g_pinv @ g_matrix
        y_vector = y_multiply @ np.ones(product_cols)

        x_vector = (
            mp_inverse @ self.product_matrix @ y_vector
            + (
                np.eye(reactant_cols)
                - mp_inverse @ self.reactant_matrix
            )
            @ np.ones(reactant_cols)
        )

        coefficients = np.concatenate((x_vector, y_vector))
        return self._zero_noise(coefficients)

    def _comb_algorithm(
        self, max_number_of_iterations: float = 1e8
    ) -> npt.NDArray[np.int32] | None:
        """
        Matrix combinatorial algorithm for reaction balancing.

        Finds a solution solution of a Diophantine matrix equation
        by simply enumerating of all possible solutions of number_of_iterations
        coefficients. The solution space is created by Cartesian product
        (in this case, *np.meshgrid* function), and therefore it is very
        limited by memory. There must a better, clever and fast solution
        to this!

        Important:
            Only for integer coefficients less than 128. Only for reactions
            with total compound count <=10.
            A GPU-accelerated version of this method can be done by importing
            CuPy and replacing np. with cp.

        Note:
            All possible variations of coefficients vectors are
            combinations = max_coefficients**number_of_compounds,
            therefore this method is most effective for reaction with
            small numbers of compounds.

        Returns:
            A 1D NumPy array of calculated coefficients of None if can't compute
        """
        byte = 127
        number_of_compounds = self.reaction_matrix.shape[1]
        if number_of_compounds > 10:
            raise ValueError("Sorry, this method is only for n of compound <=10")

        number_of_iterations = int(
            max_number_of_iterations ** (1 / number_of_compounds)
        )

        number_of_iterations = min(number_of_iterations, byte)

        trans_reaction_matrix = (self.reaction_matrix).T
        lenght = self.reactant_matrix.shape[1]
        old_reactants = trans_reaction_matrix[:lenght].astype("ushort")
        old_products = trans_reaction_matrix[lenght:].astype("ushort")
        for i in range(2, number_of_iterations + 2):
            cart_array = (np.arange(1, i, dtype="ubyte"),) * number_of_compounds
            permuted = np.array(np.meshgrid(*cart_array), dtype="ubyte").T.reshape(
                -1, number_of_compounds
            )
            filter = np.asarray([i - 1], dtype="ubyte")
            permuted = permuted[np.any(permuted == filter, axis=1)]
            # print("calculating max coef %s of %s" % (i-1, number_of_iterations), end='\r', flush=False)
            reactants_vectors = permuted[:, :lenght]
            products_vectors = permuted[:, lenght:]
            del permuted
            reactants = (old_reactants[None, :, :] * reactants_vectors[:, :, None]).sum(
                axis=1
            )
            products = (old_products[None, :, :] * products_vectors[:, :, None]).sum(
                axis=1
            )
            diff = np.subtract(reactants, products)
            del reactants
            del products
            where = np.where(~diff.any(axis=1))[0]
            if np.any(where):
                if where.shape[0] == 1:
                    idx = where
                else:
                    idx = where[0]
                # print("")
                return np.array(
                    np.concatenate(
                        (
                            reactants_vectors[idx].flatten(),
                            products_vectors[idx].flatten(),
                        )
                    )
                )
            gc.collect()
        # print("")
        return None

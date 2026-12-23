using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Bivectors
{
    using RealMatrix = Matrix<double>;
    using RealVector = Vector<double>;

    /// <summary>
    /// A bivector in a canonical quadratic space, whose metric is diagonal with entries ±1 or 0. Its blades are
    /// computed as a list of Euclidean-orthonormal planes (U1, U2) with weights, so that B = Σₖ wₖ U1ₖ∧U2ₖ.
    /// </summary>
    public sealed class CanonicalBivector :
        QuadraticBivector<CanonicalQuadraticSpace, CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>
    {

        // Every plane reaching the subspace layer must be Euclidean-orthonormal, because EnumerateCanonicalPlanes builds
        // subspaces with assumeOrthonormal: true. Each plane is re-orthonormalised here while preserving its wedge:
        // weight·u1∧u2 = weight'·e1∧e2. Planes whose weight is at round-off relative to ‖C‖ are dropped. Their directions
        // are arbitrary, and removing them changes C by at most rel·‖C‖.
        private static List<(RealVector U1, RealVector U2, double Weight)> CanonicalizePlanes(
            IEnumerable<(RealVector U1, RealVector U2, double Weight)> planes, double cNorm)
        {
            const double rel = 1e-9;
            var floor = rel * cNorm;
            var result = new List<(RealVector U1, RealVector U2, double Weight)>();

            foreach (var (u1, u2, weight) in planes)
            {
                if (!double.IsFinite(weight))
                    throw new InvalidOperationException("Canonical plane weight is NaN or infinity.");

                // Drop planes whose weight is at round-off level.
                if (Math.Abs(weight) <= floor)
                    continue;

                // Re-orthonormalise the plane; if that fails, it is acceptable only when its wedge is also at round-off.
                if (TryOrthonormalPlane(u1, u2, weight, rel, out var plane))
                {
                    result.Add(plane);
                    continue;
                }

                var wedgeNorm = Math.Abs(weight) * u1.L2Norm() * u2.L2Norm();
                if (wedgeNorm > floor)
                    throw new InvalidOperationException("Canonical plane could not be orthonormalised above round-off.");
            }

            return result;
        }

        /// <summary>
        /// Adds the plane spanned by the two dominant singular vectors of a block, provided the block has rank 0 or 2
        /// (within rel·‖C‖). A block of rank 0 adds nothing. A block of any other rank is rejected.
        /// </summary>
        /// <returns>False when the block's rank is not 0 or 2.</returns>
        private static bool TryAddRankTwoPlane(RealMatrix block, double cNorm, List<(RealVector U1, RealVector U2, double Weight)> planes)
        {
            var svd = block.SafeSvd(true);
            var rank = svd.S.Count(x => x > 1e-9 * cNorm);
            if (rank == 0) return true;
            if (rank != 2) return false;

            var p = svd.U.Column(0);
            var q = svd.U.Column(1);
            planes.Add((p, q, p.DotProduct(block * q)));
            return true;
        }

        /// <summary>
        /// Recovers the planes that make up the null block C0 = P0·C·P0ᵀ, where P0 projects onto the kernel of S = (C·M)².
        /// Planes of rank-two blocks are read directly from the SVD. Mixed blocks are split using the Gram matrix in the M⁺ metric.
        /// Returns null if the planes cannot be recovered reliably.
        /// </summary>
        private static List<(RealVector U1, RealVector U2, double Weight)>? NullBlockPlanes(DenseMatrix c0, double[] eta, double cNorm)
        {
            const double rel = 1e-9;
            var n = c0.RowCount;
            var planes = new List<(RealVector U1, RealVector U2, double Weight)>();

            var svd0 = c0.SafeSvd(true);
            var rank0 = svd0.S.Count(x => x > rel * cNorm);
            if (rank0 == 0) return planes;

            // A rank-2 null block is a single plane: its range gives the plane directly.
            if (rank0 == 2)
            {
                var p = svd0.U.Column(0);
                var q = svd0.U.Column(1);
                planes.Add((p, q, p.DotProduct(c0 * q)));
                return planes;
            }

            // Mixed planes h_j∧b_j with M·h_j = 0. From G0 = C0·M = Σ_j h_j·u_jᵀ with u_j = w_j·M·b_j.
            var g0 = ScaleColumns(c0, eta);
            var gSvd = g0.SafeSvd(true);
            var gMax = gSvd.S.Max();
            var k = gSvd.S.Count(x => x > rel * gMax);
            if (k > 0)
            {
                // hb is an orthonormal basis of range(G0), and uc holds the matching coordinates of G0 in that basis.
                var hb = gSvd.U.SubMatrix(0, n, 0, k);                              // orthonormal basis of range(G0)
                var uc = hb.TransposeThisAndMultiply(g0);                             // k×n
                var mp = DenseMatrix.OfDiagonalArray(eta.Select(x => x != 0.0 ? 1.0 / x : 0.0).ToArray());

                // Gram matrix of the coordinates in the M⁺ metric. It is symmetric and k×k.
                var gram = uc * mp * uc.Transpose();

                var gramArray = new double[k, k];
                for (var i = 0; i < k; i++)
                    for (var j = 0; j < k; j++)
                        gramArray[i, j] = gram[i, j];

                // Diagonalise the Gram matrix with Jacobi rotations. Any eigenvalue at round-off makes the recovery unreliable.
                var (lambda, q) = JacobiEigen(gramArray);
                var lambdaMax = lambda.Max(x => Math.Abs(x));
                if (lambda.Any(x => Math.Abs(x) <= rel * lambdaMax)) return null;

                // tArray = Q·diag(√|λ|) scales the heads. sArray = diag(1/√|λ|)·Qᵀ is its inverse, which recovers the u_j.
                var tArray = new double[k, k];      // T = Q·diag(√|λ|); heads = hb·T
                var sArray = new double[k, k];      // S = T⁻¹ = diag(1/√|λ|)·Qᵀ
                for (var i = 0; i < k; i++)
                    for (var j = 0; j < k; j++)
                    {
                        tArray[i, j] = q[i, j] * Math.Sqrt(Math.Abs(lambda[j]));
                        sArray[i, j] = q[j, i] / Math.Sqrt(Math.Abs(lambda[i]));
                    }

                // heads are the vectors hⱼ in the range of G0; uMatrix holds the uⱼ; partners holds M⁺·uⱼ.
                var heads = hb * DenseMatrix.OfArray(tArray);
                var uMatrix = uc.Transpose() * DenseMatrix.OfArray(sArray).Transpose();
                var partners = mp * uMatrix;

                // Form each plane from its head hⱼ and partner. The head is normalised, and the plane is re-orthonormalised.
                for (var j = 0; j < k; j++)
                {
                    var h = heads.Column(j);
                    var v = partners.Column(j);
                    var hNorm = h.L2Norm();
                    var p = h / hNorm;

                    if (!TryOrthonormalPlane(p, v, hNorm, rel, out var plane))
                        return null;

                    planes.Add(plane);
                }
            }

            // The remainder lies in ker M, where every plane has zero generator. Split it with the Euclidean Schur method.
            var remainder = DenseMatrix.OfMatrix(c0);
            foreach (var (p, q, w) in planes)
                remainder.Subtract((p.OuterProduct(q) - q.OuterProduct(p)) * w, remainder);
            if (ScaleColumns(remainder, eta).FrobeniusNorm() > 1e-9 * cNorm) return null;

            planes.AddRange(SkewSymmetricPlanes.Decompose(remainder, null));
            return planes;
        }

        // Returns a Euclidean-orthonormal plane (U1, U2, Weight') with Weight'·U1∧U2 = weight·a∧b. The vector a fixes the
        // first direction. The component of b along a is removed with two Gram–Schmidt passes, which bring the residual
        // to round-off level.
        private static bool TryOrthonormalPlane(RealVector a, RealVector b, double weight, double rel,
            out (RealVector U1, RealVector U2, double Weight) plane)
        {
            plane = default;

            var aNorm = a.L2Norm();
            if (!(aNorm > 0.0) || !double.IsFinite(aNorm))
                return false;

            var e1 = a / aNorm;
            var bNorm = Math.Max(b.L2Norm(), double.Epsilon);

            // Two passes of Gram–Schmidt remove the component of b along e1.
            var perp = b - e1.DotProduct(b) * e1;
            perp -= e1.DotProduct(perp) * e1;

            // The plane is rejected when the perpendicular part is too small compared to b, since its direction is then noise.
            var rho = perp.L2Norm();
            if (!(rho > rel * bNorm))
                return false;

            plane = (e1, perp / rho, weight * aNorm * rho);
            return true;
        }

        /// <summary>
        /// Verifies that the planes are invariant under L and that their generators commute. Each plane must map to
        /// itself under L, and the generators must pairwise commute and have zero trace products.
        /// </summary>
        private static bool VerifyInvariantCommuting(DenseMatrix l, List<(RealVector U1, RealVector U2, double Weight)> planes, double[] eta, double lNorm)
        {
            var n = l.RowCount;
            var generators = new List<RealMatrix>(planes.Count);
            foreach (var (u1, u2, w) in planes)
            {
                var basis = new DenseMatrix(n, 2);
                basis.SetColumn(0, u1);
                basis.SetColumn(1, u2);

                // Invariance: L·Q should lie in the span of Q, meaning that L·Q = Q·(Qᵀ·L·Q) to within tolerance.
                var lq = l * basis;
                if ((lq - basis * basis.TransposeThisAndMultiply(lq)).FrobeniusNorm() > 1e-8 * lNorm) return false;

                // The plane's generator is w·(u1·u2ᵀ − u2·u1ᵀ)·M, which is the isometry generator of that plane.
                generators.Add(ScaleColumns(u1.OuterProduct(u2) - u2.OuterProduct(u1), eta) * w);
            }

            // The generators must commute, and the traces of their products must vanish.
            var scale = lNorm * lNorm;
            for (var i = 0; i < generators.Count; i++)
                for (var j = i + 1; j < generators.Count; j++)
                {
                    var product = generators[i] * generators[j];
                    if ((product - generators[j] * generators[i]).FrobeniusNorm() > 1e-8 * scale) return false;
                    if (Math.Abs(product.Trace()) > 1e-8 * scale) return false;
                }
            return true;
        }

        /// <summary>Returns a copy of a matrix whose column j is multiplied by d[j], that is, a·diag(d).</summary>
        private static DenseMatrix ScaleColumns(RealMatrix a, double[] d)
        {
            var result = DenseMatrix.OfMatrix(a);
            for (var j = 0; j < d.Length; j++)
                result.SetColumn(j, result.Column(j) * d[j]);
            return result;
        }

        /// <summary>
        /// Groups values that lie within <paramref name="tolerance"/> of their neighbour in sorted order, and returns the
        /// mean of each group. This merges numerically repeated eigenvalues into a single representative.
        /// </summary>
        private static List<double> ClusterValues(IEnumerable<double> values, double tolerance)
        {
            var groups = new List<List<double>>();
            foreach (var v in values.OrderBy(x => x))
            {
                if (groups.Count > 0 && Math.Abs(v - groups[^1][^1]) <= tolerance)
                    groups[^1].Add(v);
                else
                    groups.Add([v]);
            }
            return groups.Select(g => g.Average()).ToList();
        }

        // Cyclic Jacobi method for a real symmetric matrix. Returns the eigenvalues and the eigenvectors as the columns of V.
        private static (double[] Values, double[,] Vectors) JacobiEigen(double[,] symmetric)
        {
            var n = symmetric.GetLength(0);
            var a = (double[,])symmetric.Clone();
            var v = new double[n, n];
            for (var i = 0; i < n; i++) v[i, i] = 1.0;

            // Sweep over all off-diagonal pairs (p, q) until the off-diagonal energy is negligible or 100 sweeps have run.
            for (var sweep = 0; sweep < 100; sweep++)
            {
                var off = 0.0;
                for (var p = 0; p < n; p++)
                    for (var q = p + 1; q < n; q++)
                        off += a[p, q] * a[p, q];
                if (off <= 1e-300) break;

                for (var p = 0; p < n; p++)
                    for (var q = p + 1; q < n; q++)
                    {
                        if (a[p, q] == 0.0) continue;

                        // Choose the Jacobi rotation (c, s) that annihilates the entry a[p, q].
                        var theta = (a[q, q] - a[p, p]) / (2.0 * a[p, q]);
                        // θ² overflows for a huge θ; t is then 1/(2θ).
                        var t = Math.Abs(theta) > 1e150
                            ? 0.5 / theta
                            : (theta >= 0.0 ? 1.0 : -1.0) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1.0));
                        var c = 1.0 / Math.Sqrt(t * t + 1.0);
                        var s = t * c;

                        // Apply the rotation from the left to the columns p and q of A.
                        for (var k = 0; k < n; k++)
                        {
                            var akp = a[k, p]; var akq = a[k, q];
                            a[k, p] = c * akp - s * akq;
                            a[k, q] = s * akp + c * akq;
                        }
                        // Apply the rotation from the right to the rows p and q of A, which keeps A symmetric.
                        for (var k = 0; k < n; k++)
                        {
                            var apk = a[p, k]; var aqk = a[q, k];
                            a[p, k] = c * apk - s * aqk;
                            a[q, k] = s * apk + c * aqk;
                        }
                        // Accumulate the same rotation into the eigenvector matrix.
                        for (var k = 0; k < n; k++)
                        {
                            var vkp = v[k, p]; var vkq = v[k, q];
                            v[k, p] = c * vkp - s * vkq;
                            v[k, q] = s * vkp + c * vkq;
                        }
                    }
            }

            // After convergence the diagonal of A holds the eigenvalues.
            var values = new double[n];
            for (var i = 0; i < n; i++) values[i] = a[i, i];
            return (values, v);
        }

        /// <summary>Adds two canonical bivectors coefficient by coefficient.</summary>
        /// <exception cref="ArgumentException">The operands do not share the same metric.</exception>
        public static CanonicalBivector operator +(CanonicalBivector a, CanonicalBivector b)
        {
            if (!a.BaseSpace.IsSameMetric(b.BaseSpace))
                throw new ArgumentException("Cannot add bivectors from different metric spaces.");

            return new CanonicalBivector(a.BaseSpace, a.CoefficientsMatrix + b.CoefficientsMatrix);
        }

        /// <summary>Subtracts one canonical bivector from another coefficient by coefficient.</summary>
        /// <exception cref="ArgumentException">The operands do not share the same metric.</exception>
        public static CanonicalBivector operator -(CanonicalBivector a, CanonicalBivector b)
        {
            if (!a.BaseSpace.IsSameMetric(b.BaseSpace))
                throw new ArgumentException("Cannot subtract bivectors from different metric spaces.");

            return new CanonicalBivector(a.BaseSpace, a.CoefficientsMatrix - b.CoefficientsMatrix);
        }

        /// <summary>Multiplies a bivector by a real scalar on the right.</summary>
        public static CanonicalBivector operator *(CanonicalBivector bivectorBase, double scalar)
        {
            return new CanonicalBivector(bivectorBase.BaseSpace, bivectorBase.CoefficientsMatrix * scalar);
        }

        /// <summary>Multiplies a bivector by a real scalar on the left.</summary>
        public static CanonicalBivector operator *(double scalar, CanonicalBivector bivectorBase)
        {
            return bivectorBase * scalar;
        }

        /// <summary>Divides every coefficient of a bivector by a real scalar.</summary>
        public static CanonicalBivector operator /(CanonicalBivector bivectorBase, double scalar)
        {
            return new CanonicalBivector(bivectorBase.BaseSpace, bivectorBase.CoefficientsMatrix / scalar);
        }

        /// <summary>Cached list of canonical planes (U1, U2, Weight); null until first computed and reset on mutation.</summary>
        private List<(RealVector U1, RealVector U2, double Weight)>? _canonicalPlanes;

        /// <summary>Creates a bivector in the given canonical space from an already validated coefficient matrix.</summary>
        internal CanonicalBivector(CanonicalQuadraticSpace spaceBase, RealMatrix coefficientMatrix)
            : base(spaceBase, coefficientMatrix)
        {
        }

        /// <summary>
        /// Enumerates the canonical planes as canonical subspaces. Each plane's basis is its pair of Euclidean-orthonormal
        /// vectors, and the subspace weight is the plane's weight. The planes are computed once and cached.
        /// </summary>
        private IEnumerable<CanonicalSubspace> EnumerateCanonicalPlanes()
        {
            var planes = _canonicalPlanes ??= ComputeCanonicalPlanes();
            var dim = BaseSpace.Dimensions;

            foreach (var (u1, u2, weight) in planes)
            {
                var basis = new DenseMatrix(dim, 2);
                basis.SetColumn(0, u1);
                basis.SetColumn(1, u2);

                yield return BaseSpace.Subspace(basis, weight, assumeOrthonormal: true);
            }
        }

        /// <summary>
        /// Computes the canonical plane decomposition of the coefficient matrix. In low dimension or for a definite
        /// metric, the Euclidean Schur-based decomposition is exact. Otherwise the spectral method (non-degenerate
        /// metrics) and the metric-commuting method are tried first. If the planes do not commute, which happens for
        /// split signatures when L has complex quadruples of eigenvalues, a warning is raised through
        /// <see cref="NumericalAccuracy"/>. The planes are then re-orthonormalised.
        /// </summary>
        private List<(RealVector U1, RealVector U2, double Weight)> ComputeCanonicalPlanes()
        {
            var dim = BaseSpace.Dimensions;

            // Work on an exactly skew copy of the coefficients.
            var c = DenseMatrix.OfMatrix(CoefficientsMatrix);
            c.EnforceSkewSymmetryInPlace();

            var cNorm = c.FrobeniusNorm();
            if (!double.IsFinite(cNorm))
                throw new InvalidOperationException("Bivector coefficients contain NaN or infinity.");

            // The zero bivector has no planes.
            if (cNorm == 0.0)
                return [];

            // The Euclidean method is used directly when the dimension is at most 3 or the metric is definite.
            // In dimension 3 or less every skew matrix has rank at most 2, so the bivector is simple. For a definite
            // metric the Euclidean orthogonality of the planes is also metric orthogonality, so the Euclidean planes are correct.
            var useEuclideanForm =
                dim <= 3 ||
                BaseSpace.IsPositiveDefinite ||
                BaseSpace.IsNegativeDefinite;

            if (useEuclideanForm)
                return CanonicalizePlanes(SkewSymmetricPlanes.Decompose(c, null), cNorm);

            var eta = BaseSpace.Eta;
            var raw = (BaseSpace.IsDegenerate ? null : TryDecomposeSpectral(c, eta, cNorm))
                      ?? TryDecomposeMetricCommuting(c, eta, cNorm)
                      ?? SkewSymmetricPlanes.Decompose(c, null);

            var l = ScaleColumns(c, eta);
            if (!VerifyInvariantCommuting(l, raw, eta, Math.Max(l.FrobeniusNorm(), double.Epsilon)))
                NumericalAccuracy.Warn(
                    "This bivector has no decomposition into commuting real blades in this metric, or it could not be computed. The returned blades sum to the bivector but do not commute, so the product of their exponentials differs from its exponential."
                );

            return CanonicalizePlanes(raw, cNorm);
        }

        // Invariant decomposition for a non-degenerate diagonal metric in O(n³) operations. L = C·M is metric-skew, so
        // S = L² is metric-self-adjoint and commutes with L. The generalised eigenspaces of S for different eigenvalues
        // are metric-orthogonal and invariant under L, so C splits into its metric projections on them. In an eigenspace
        // with a real eigenvalue μ ≠ 0, a vector v with ⟨v, v⟩ ≠ 0 spans the invariant plane (v, L·v), and the metric
        // complement of that plane is invariant again, which splits repeated eigenvalues. A complex pair of eigenvalues
        // of S occurs only for p, q ≥ 2, and its 4-dimensional block has no commuting real blades; it is then split into
        // Euclidean planes. Returns null when the splitting fails numerically.
        private static List<(RealVector U1, RealVector U2, double Weight)>? TryDecomposeSpectral(DenseMatrix c, double[] eta, double cNorm)
        {
            var n = c.RowCount;
            var l = ScaleColumns(c, eta);
            var s = (DenseMatrix)(l * l);
            var lScale = l.SafeSvd(false).S.Max();
            var sScale = Math.Max(s.SafeSvd(false).S.Max(), double.Epsilon);
            var planes = new List<(RealVector U1, RealVector U2, double Weight)>();

            // The generalised kernel of L, and its metric complement on which L is invertible.
            var kernel = GeneralizedKernel(l, 1e-10 * lScale);
            var rest = MetricComplementWithin(DenseMatrix.CreateIdentity(n), kernel, eta);
            if (kernel.ColumnCount + rest.ColumnCount != n) return null;

            if (rest.ColumnCount > 0)
            {
                var m = rest.ColumnCount;
                var restricted = rest.TransposeThisAndMultiply(s * rest);
                if (!alglib.rmatrixevd(restricted.ToArray(), m, 1, out var re, out var im, out _, out var vectorArray)) return null;

                var vectors = DenseMatrix.OfArray(vectorArray);
                var tolerance = 1e-8 * sScale;

                // Real eigenvalues come in pairs (v and L·v). Rounding can separate a pair by more than a fixed
                // tolerance if S is far from normal, so the sorted values are paired first and equal pairs merged then.
                var real = Enumerable.Range(0, m).Where(i => Math.Abs(im[i]) <= tolerance).OrderBy(i => re[i]).ToList();
                if (real.Count % 2 != 0) return null;

                var groups = new List<List<int>>();
                foreach (var pair in real.Chunk(2))
                {
                    var center = pair.Average(i => re[i]);
                    if (groups.Count > 0 && Math.Abs(center - groups[^1].Average(i => re[i])) <= Math.Max(tolerance, 1e-8 * Math.Abs(center)))
                        groups[^1].AddRange(pair);
                    else
                        groups.Add([.. pair]);
                }

                foreach (var group in groups)
                {
                    // ALGLIB stores the real and imaginary parts of a complex pair in two columns. For a pair within
                    // the tolerance of the real axis they span the same invariant subspace.
                    var space = OrthonormalSpan(DenseMatrix.OfColumnVectors(group.Select(i => rest * vectors.Column(i))));
                    if (space.ColumnCount != group.Count)
                    {
                        // Nearly parallel eigenvectors: L·v often supplies the missing direction.
                        space = OrthonormalSpan((DenseMatrix)space.Append(l * space));
                        if (space.ColumnCount != group.Count) return null;

                        var image = s * space;
                        if ((image - space * space.TransposeThisAndMultiply(image)).FrobeniusNorm() > tolerance) return null;
                    }

                    while (space.ColumnCount >= 2)
                    {
                        // The vector of the space with the largest metric norm.
                        var gram = space.TransposeThisAndMultiply(ScaleRows(space, eta));
                        var evd = ((gram + gram.Transpose()) * 0.5).Evd(Symmetricity.Symmetric);
                        var values = evd.EigenValues.Select(x => x.Real).ToArray();
                        var pick = Enumerable.Range(0, values.Length).MaxBy(i => Math.Abs(values[i]));
                        if (!(Math.Abs(values[pick]) > 1e-10)) return null;

                        var v = space * evd.EigenVectors.Column(pick);
                        var plane = OrthonormalSpan(DenseMatrix.OfColumnVectors(v, l * v));
                        if (plane.ColumnCount != 2) return null;

                        if (MetricProjectedBlock(c, plane, eta) is not { } block || !TryAddRankTwoPlane(block, cNorm, planes)) return null;

                        var remaining = MetricComplementWithin(space, plane, eta);
                        if (remaining.ColumnCount != space.ColumnCount - 2) return null;
                        space = remaining;
                    }
                }

                // Complex eigenvalues: collect each value with its conjugate and equal values, and split the block.
                var complex = Enumerable.Range(0, m).Where(i => Math.Abs(im[i]) > tolerance).ToList();
                while (complex.Count > 0)
                {
                    var (x, y) = (re[complex[0]], Math.Abs(im[complex[0]]));
                    var limit = Math.Max(tolerance, 1e-8 * Math.Sqrt(x * x + y * y));
                    var members = complex.Where(i => Math.Abs(re[i] - x) + Math.Abs(Math.Abs(im[i]) - y) <= limit).ToList();
                    complex.RemoveAll(members.Contains);

                    var basis = OrthonormalSpan(DenseMatrix.OfColumnVectors(members.Select(i => rest * vectors.Column(i))));
                    if (MetricProjectedBlock(c, basis, eta) is not { } block) return null;
                    planes.AddRange(SkewSymmetricPlanes.Decompose(SkewPart(block)));
                }
            }

            if (kernel.ColumnCount > 0)
            {
                if (MetricProjectedBlock(c, kernel, eta) is not { } block) return null;
                if (!TryAddRankTwoPlane(block, cNorm, planes))
                    planes.AddRange(SkewSymmetricPlanes.Decompose(SkewPart(block)));
            }

            var residual = DenseMatrix.OfMatrix(c);
            foreach (var (u1, u2, w) in planes)
                residual.Subtract((u1.OuterProduct(u2) - u2.OuterProduct(u1)) * w, residual);

            return residual.FrobeniusNorm() <= 1e-9 * cNorm ? planes : null;

            static DenseMatrix SkewPart(RealMatrix a) => DenseMatrix.OfMatrix((a - a.Transpose()) * 0.5);
        }

        /// <summary>
        /// An orthonormal basis of the generalised kernel of a square matrix, by the staircase method: the kernel of a is
        /// split off with an orthogonal transformation, and the step is repeated on the remaining diagonal block.
        /// </summary>
        private static DenseMatrix GeneralizedKernel(DenseMatrix a, double tolerance)
        {
            var n = a.RowCount;
            var found = new DenseMatrix(n, 0);
            RealMatrix rest = DenseMatrix.CreateIdentity(n);

            while (rest.ColumnCount > 0)
            {
                var svd = rest.TransposeThisAndMultiply(a * rest).SafeSvd();
                var rank = svd.S.Count(x => x > tolerance);
                var size = rest.ColumnCount;
                if (rank == size) break;

                var v = svd.VT.Transpose();
                found = (DenseMatrix)found.Append(rest * v.SubMatrix(0, size, rank, size - rank));
                if (rank == 0) break;
                rest = rest * v.SubMatrix(0, size, 0, rank);
            }

            return found;
        }

        /// <summary>An orthonormal basis of the column span, with a relative rank tolerance of 10⁻¹⁰.</summary>
        private static DenseMatrix OrthonormalSpan(DenseMatrix a)
        {
            if (a.ColumnCount == 0) return a;

            var svd = a.SafeSvd();
            var rank = svd.S[0] > 0 ? svd.S.Count(x => x > 1e-10 * svd.S[0]) : 0;

            return rank == 0 ? new DenseMatrix(a.RowCount, 0) : DenseMatrix.OfMatrix(svd.U.SubMatrix(0, a.RowCount, 0, rank));
        }

        /// <summary>The vectors of span(w) that are metric-orthogonal to span(b), as orthonormal columns; w has orthonormal columns.</summary>
        private static DenseMatrix MetricComplementWithin(DenseMatrix w, DenseMatrix b, double[] eta)
        {
            if (b.ColumnCount == 0 || w.ColumnCount == 0) return w;

            var svd = b.TransposeThisAndMultiply(ScaleRows(w, eta)).SafeSvd();
            var rank = svd.S.Count(x => x > 1e-10 * Math.Max(svd.S[0], double.Epsilon));
            var size = w.ColumnCount;

            return rank == size
                ? new DenseMatrix(w.RowCount, 0)
                : (DenseMatrix)(w * svd.VT.SubMatrix(rank, size - rank, 0, size).Transpose());
        }

        /// <summary>
        /// The part Π·C·Πᵀ of C in span(b), where Π = b·(bᵀMb)⁻¹·bᵀM is the metric projector. Returns null if the metric
        /// is degenerate on span(b).
        /// </summary>
        private static DenseMatrix? MetricProjectedBlock(DenseMatrix c, DenseMatrix b, double[] eta)
        {
            var weighted = ScaleRows(b, eta);
            var gram = b.TransposeThisAndMultiply(weighted);
            var singularValues = gram.SafeSvd(false).S;
            if (!(singularValues.Min() > 1e-12 * singularValues.Max())) return null;

            var projector = b * gram.Solve(weighted.Transpose());

            return (DenseMatrix)(projector * c * projector.Transpose());
        }

        /// <summary>Returns diag(d)·a.</summary>
        private static DenseMatrix ScaleRows(RealMatrix a, double[] d)
            => DenseMatrix.Create(a.RowCount, a.ColumnCount, (i, j) => d[i] * a[i, j]);

        // Invariant commuting decomposition for a diagonal metric M = diag(η), degenerate or not. Let L = C·M and S = L².
        // Each invariant plane lies in one spectral block of S. Spectral projectors, which are not orthogonal, split C into
        // block parts that sum to C. The null block (the kernel of S) is handled separately by NullBlockPlanes.
        // Returns null when the decomposition cannot be verified; the caller then falls back to the Euclidean method.
        //
        // The rank of Sᵏ, which finds the nilpotent part, is counted above a round-off threshold of 64·n·eps for S scaled to σ₁ = 1.
        // A plane with a genuine but small eigenvalue μ of S contributes a singular value of about μᵏ to Sᵏ. A larger
        // threshold would count such a plane as part of the kernel, although S is invertible on it. A truly nilpotent
        // part leaves only round-off, about k·n·eps·σ₁ᵏ, in Sᵏ, which stays below the threshold.
        private List<(RealVector U1, RealVector U2, double Weight)>? TryDecomposeMetricCommuting(DenseMatrix c, double[] eta, double cNorm)
        {
            const double rel = 1e-9;
            const double machineEpsilon = 2.220446049250313e-16;

            var n = c.RowCount;
            var identity = DenseMatrix.CreateIdentity(n);
            var nilpotencyRel = 64.0 * n * machineEpsilon;

            // L = C·M and S = L².
            var l = ScaleColumns(c, eta);
            var s = (DenseMatrix)(l * l);
            var sScale = Math.Max(s.SafeSvd(false).S.Max(), double.Epsilon);

            // Find the nilpotency index k of S: the first k with rank(S^k) = rank(S^(k+1)).
            // Then V0 = ker S^k and R = range S^k, which together split the space.
            // The powers are those of S/σ₁, because σ₁ᵏ overflows or underflows for large k.
            // Entry by entry, because 1/σ₁ is infinite for S = 0, where sScale is the smallest positive number.
            var unitS = (DenseMatrix)s.Map(x => x / sScale);
            var powers = new List<DenseMatrix> { identity };
            var ranks = new List<int>();
            var power = identity;
            for (var k = 1; k <= n + 1; k++)
            {
                power = (DenseMatrix)(power * unitS);
                powers.Add(power);
                ranks.Add(power.SafeSvd(false).S.Count(x => x > nilpotencyRel));
                if (ranks.Count > 1 && ranks[^1] == ranks[^2]) break;
            }

            var idx = 0;
            while (idx < ranks.Count - 1 && ranks[idx] != ranks[idx + 1]) idx++;
            var r = ranks[idx];
            var skSvd = powers[idx + 1].SafeSvd(true);

            // Build the basis [kernel basis | range basis] of S^k, and a matrix that keeps only the kernel columns.
            var basis = new DenseMatrix(n, n);          // [kernel basis | range basis]
            var kernelOnly = new DenseMatrix(n, n);     // [kernel basis | 0]
            for (var j = 0; j < n - r; j++)
            {
                var kv = skSvd.VT.Row(r + j);
                basis.SetColumn(j, kv);
                kernelOnly.SetColumn(j, kv);
            }
            for (var j = 0; j < r; j++)
                basis.SetColumn(n - r + j, skSvd.U.Column(j));

            // p0 is the projector onto V0 along R, and pr = I − p0 is the projector onto R along V0.
            var basisInverse = (DenseMatrix)basis.Inverse();
            var p0 = (DenseMatrix)(kernelOnly * basisInverse);
            var pr = (DenseMatrix)(identity - p0);

            // On the range R, S is invertible. Its spectral projectors are built from the distinct eigenvalues μ of S|R.
            var nonzeroProjectors = new List<DenseMatrix>();
            if (r > 0)
            {
                var sInBasis = basisInverse * s * basis;
                var sr = sInBasis.SubMatrix(n - r, r, n - r, r);        // S restricted to R
                var coupling = sInBasis.SubMatrix(0, n - r, n - r, r).FrobeniusNorm()
                             + sInBasis.SubMatrix(n - r, r, 0, n - r).FrobeniusNorm();

                // The decomposition requires S to be block diagonal with respect to V0 and R.
                if (coupling > 1e-8 * sScale) return null;

                // Eigenvalues of S|R must be real.
                // The QR iteration of Math.NET has a fixed limit of steps and can stop without a result, so
                // the ALGLIB solver is used here.
                if (!alglib.rmatrixevd(sr.ToArray(), r, 0, out var srEigenvalues, out var srImaginaryParts, out _, out _)) return null;
                if (srImaginaryParts.Any(x => Math.Abs(x) > 1e-7 * sScale)) return null;

                // Group nearly equal eigenvalues, then build the Lagrange-type spectral projector for each distinct value λ:
                // proj = pr·Π_{μ≠λ} (S − μI)/(λ − μ).
                var mus = ClusterValues(srEigenvalues, rel * sScale);
                foreach (var lambda in mus)
                {
                    var proj = pr;
                    foreach (var mu in mus)
                        if (mu != lambda)
                            proj = (DenseMatrix)((proj * (s - identity * mu)) * (1.0 / (lambda - mu)));
                    nonzeroProjectors.Add(proj);
                }
            }

            // Each spectral block of C, namely proj·C·projᵀ, should be a single plane. Extract it from its SVD.
            var planes = new List<(RealVector U1, RealVector U2, double Weight)>();
            foreach (var proj in nonzeroProjectors)
                if (!TryAddRankTwoPlane(proj * c * proj.Transpose(), cNorm, planes)) return null;

            // The null block C0 = P0·C·P0ᵀ carries the planes that lie in the kernel of S.
            var nullPlanes = NullBlockPlanes((DenseMatrix)(p0 * c * p0.Transpose()), eta, cNorm);
            if (nullPlanes is null) return null;
            planes.AddRange(nullPlanes);

            // Planes whose weight is at round-off have noisy directions. They contribute nothing to C but break
            // L-invariance, so they are removed before the residual and invariance checks. Their removal changes C
            // by at most rel·‖C‖, which the residual check below still bounds.
            planes.RemoveAll(p => Math.Abs(p.Weight) <= rel * cNorm);

            // The planes must reproduce C to within the tolerance; otherwise the decomposition is rejected.
            var residual = DenseMatrix.OfMatrix(c);
            foreach (var (u1, u2, w) in planes)
                residual.Subtract((u1.OuterProduct(u2) - u2.OuterProduct(u1)) * w, residual);
            if (residual.FrobeniusNorm() > 1e-9 * cNorm) return null;

            // Finally verify that every plane is invariant under L and that the generators commute.
            var lNorm = Math.Max(l.FrobeniusNorm(), double.Epsilon);
            return VerifyInvariantCommuting(l, planes, eta, lNorm) ? planes : null;
        }

        /// <summary>Clears the plane cache in addition to the base-class caches whenever the coefficients change.</summary>
        protected override void InvalidateCaches()
        {
            _canonicalPlanes = null;
            base.InvalidateCaches();
        }

        /// <summary>Returns the canonical planes as invariant subspaces.</summary>
        public override IEnumerable<CanonicalSubspace> GetInvariantSubspaces() => EnumerateCanonicalPlanes();

        /// <summary>Returns the canonical planes as commuting subspaces.</summary>
        public override IEnumerable<CanonicalSubspace> GetCommutingSubspaces() => EnumerateCanonicalPlanes();

        /// <summary>Returns the canonical planes as blades.</summary>
        public override IEnumerable<CanonicalSubspace> DecomposeToBlades() => EnumerateCanonicalPlanes();

    }
}

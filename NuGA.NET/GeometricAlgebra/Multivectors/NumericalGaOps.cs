using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.Matrices.Orthogonal;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors
{
    public abstract partial class XGaFloat64Multivector
    {
    }

    public partial class XGaFloat64Vector
    {

    }
    
    public partial class XGaFloat64Bivector
    {
        
        /// <summary>
        /// Computes the bivector to math net vector.
        /// </summary>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Vector<double> BivectorToMathNetVector()
        {
            return BivectorToMathNetVector((int) KvSpaceDimensions);
        }

        /// <summary>
        /// Computes the bivector to math net vector.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting vector.</returns>
        public Vector<double> BivectorToMathNetVector(int size)
        {
            if ((ulong)size < KvSpaceDimensions)
                throw new InvalidOperationException();

            var vector = MathNetNumericsUtils.CreateRealVector(
                size,
                IsKVectorSparsityMoreThan(0.2)
            );

            foreach (var (id, scalar) in IdScalarPairs)
            {
                var index1 = id.FirstIndex;
                var index2 = id.LastIndex;

                var index = (int)BinaryCombinationsUtilsUInt64.CombinadicToIndex(index1, index2);

                vector.At(index, scalar);
            }

            return vector;
        }

        /// <summary>
        /// Convert bivector to its skew-symmetric Euclidean matrix representation
        /// https://en.wikipedia.org/wiki/Bivector#Properties
        /// </summary>
        /// <returns>The skew symmetric matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> ToSkewSymmetricMatrix()
        {
            return ToSkewSymmetricMatrix(VSpaceDimensions);
        }

        /// <summary>
        /// Convert bivector to its skew-symmetric Euclidean matrix representation
        /// https://en.wikipedia.org/wiki/Bivector#Properties
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The skew symmetric matrix.</returns>
        /// <exception cref="InvalidOperationException"></exception>
        public Matrix<double> ToSkewSymmetricMatrix(int size)
        {
            size = int.Max(2, size);
            
            if (size < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = MathNetNumericsUtils.CreateRealMatrix(
                size,
                IsKVectorSparsityMoreThan(0.2)
            );

            foreach (var (id, scalar) in IdScalarPairs)
            {
                var (i, j) = id.FirstIndexPair;
                    
                array.At(i, j, scalar);
                array.At(j, i, -scalar);
            }

            Debug.Assert(array.IsSkewSymmetric());

            return array;
        }

        /// <summary>
        /// Extract a column from the bivector skew-symmetric Euclidean
        /// matrix representation. This corresponds to extracting the action
        /// of the bivector on a basis vector, which is the Euclidean left-
        /// contraction product of the basis vector with the bivector.
        /// </summary>
        /// <param name="bivector">Input bivector</param>
        /// <param name="size">The size.</param>
        /// <param name="columnIndex">Column index to extract</param>
        /// <returns>Column vector as array</returns>
        public Vector<double> ToSkewSymmetricMatrixColumn(XGaFloat64Bivector bivector, int size, int columnIndex)
        {
            // This is equivalent to:
            //return Processor.ELcp(columnIndex, this).VectorToMathNetVector();

            size = int.Max(2, size);
            
            if (size < VSpaceDimensions)
                throw new InvalidOperationException();

            var columnVector = MathNetNumericsUtils.CreateRealVector(
                size,
                IsKVectorSparsityMoreThan(0.2)
            );
            
            // For skew-symmetric matrix A corresponding to bivector B,
            // the j-th column is obtained by looking at coefficients involving index j
            foreach (var (id, scalar) in bivector)
            {
                var (i, j) = id.FirstIndexPair;
                    
                // If this bivector term involves the column index
                if (j == columnIndex)
                    columnVector.At(i, scalar);
                else if (i == columnIndex) 
                    columnVector.At(j, -scalar); // Anti-symmetric property
            }
            
            return columnVector;
        }


        /// <summary>
        /// Check if bivector has tridiagonal structure (only consecutive basis bivectors)
        /// </summary>
        /// <returns>True if tridiagonal structure</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsTridiagonal()
        {
            // Check that only consecutive pairs ei ∧ e(i+1) have non-zero coefficients
            return _idScalarDictionary.Keys.All(id => id.IsDenseSet);
        }
    
        /// <summary>
        /// Check if bivector has tridiagonal structure (only consecutive basis bivectors)
        /// </summary>
        /// <param name="tolerance">Numerical tolerance</param>
        /// <returns>True if tridiagonal structure</returns>
        public bool IsNearTridiagonal(double tolerance = Float64Utils.DefaultTolerance)
        {
            // Check that only consecutive pairs ei ∧ e(i+1) have non-zero coefficients
            foreach (var (id, scalar) in _idScalarDictionary)
            {
                if (Math.Abs(scalar) < tolerance) continue;
            
                if (!id.IsDenseSet) return false; // Not consecutive
            }
        
            return true;
        }

        /// <summary>
        /// Computes a dimensionless Clustering Index (C >= 1) indicating the variance 
        /// of eigenvalue magnitudes without computing an eigendecomposition of the skew-symmetric matrix of this bivector.
        /// C near 1 indicates extreme clustering (magnitudes are identical and will stagnate Jacobi).
        /// C >> 1 indicates high dispersion (ideal for greedy sparse Jacobi).
        /// </summary>
        public double GetClusteringIndex()
        {
            var matrix = ToSkewSymmetricMatrix(); 

            // The singular values of a skew-symmetric matrix are the magnitudes of
            // its imaginary eigenvalues. Computing them directly, instead of as square
            // roots of the eigenvalues of A^T A, keeps small magnitudes accurate
            // (forming A^T A loses everything below sqrt(eps) * |A|).
            double[] mags = matrix.SafeSvd(false).S.ToArray();

            // Sort the magnitudes. They will look like [w1, w1, w2, w2...] 
            // (Or [0, w1, w1...] if N is odd)
            Array.Sort(mags);

            // Reconstruct the true 1D imaginary axis distribution
            double[] imagParts = new double[matrix.RowCount];
            int left = 0;
            int right = matrix.RowCount - 1;

            // Distribute the pairs: one gets a positive sign, one gets a negative sign
            for (int i = matrix.RowCount - 1; i >= 1; i -= 2)
            {
                imagParts[right--] = mags[i];
                imagParts[left++] = -mags[i - 1]; 
            }

            // If N is odd, the single remaining element belongs in the center (it will be ~0)
            if (left == right) 
                imagParts[left] = mags[0];

            // (Notice: imagParts is now automatically perfectly sorted!)

            // Find the minimum distance between adjacent eigenvalues (O(N) time)
            double minDistance = double.MaxValue;
            for (int i = 0; i < imagParts.Length - 1; i++)
            {
                double currentDistance = imagParts[i + 1] - imagParts[i];

                if (currentDistance < minDistance) 
                    minDistance = currentDistance;
            }

            return minDistance;
        }
        
        
        /// <summary>
        /// Create a pure rotor multivector from a 2-blade
        /// </summary>
        /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
        /// <returns>The resulting multivector.</returns>
        public XGaFloat64Multivector BladeExp(double tolerance = Float64Utils.DefaultTolerance)
        {
            var bv2 = Gp(this);
            var bladeSignature = bv2.Scalar();

            // The non-scalar part N of B * B must be negligible. Dropping it changes exp(B) by about N / 2,
            // so it is compared with the size of exp(B), which is at least 1, and not with a tiny B * B.
            // The product of two nearly parallel vectors is such a tiny blade with rounding errors.
            var nonScalarPart = bv2 - bladeSignature;

            if (nonScalarPart.EMagnitude() > tolerance * Math.Max(1d, EMagnitudeSquared()))
                throw new InvalidOperationException("Bivector is not a blade");

            return BladeExpFromSquare(bladeSignature);
        }

        /// <summary>
        /// Computes the exponential of this 2-blade given its square. The functions
        /// sin(x) / x and sinh(x) / x are smooth at zero, so no threshold is needed
        /// to separate the small angle case.
        /// </summary>
        /// <param name="bladeSignature">The scalar square of this blade.</param>
        /// <returns>The resulting multivector.</returns>
        private XGaFloat64Multivector BladeExpFromSquare(double bladeSignature)
        {
            if (bladeSignature == 0d)
                return 1d + this;

            var alpha = Math.Sqrt(Math.Abs(bladeSignature));

            return bladeSignature < 0
                ? Math.Cos(alpha) + Times(Math.Sin(alpha) / alpha)
                : Math.Cosh(alpha) + Times(Math.Sinh(alpha) / alpha);
        }

        /// <summary>
        /// Create a pure rotor multivector from a 2-blade
        /// </summary>
        /// <param name="bladeSignatureSign">The blade signature sign.</param>
        /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
        /// <returns>The resulting multivector.</returns>
        public XGaFloat64Multivector BladeExp(IntegerSign bladeSignatureSign, double tolerance = Float64Utils.DefaultTolerance)
        {
            if (bladeSignatureSign.IsZero)
                return 1d + this;

            // The sign is given by the caller, only the magnitude is computed
            var magnitude = SpSquared().Abs();

            return BladeExpFromSquare(
                bladeSignatureSign.IsNegative ? -magnitude : magnitude
            );
        }

        
        /// <summary>
        /// Reduce bivector to tridiagonal form using Householder reflections
        /// via GA operations
        /// </summary>
        /// <returns>Tuple of (tridiagonal bivector, accumulated versor)</returns>
        public (XGaFloat64Bivector tridiagonalBivector, IReadOnlyList<XGaFloat64Vector> householderVectors) ToTridiagonal(double tolerance = Float64Utils.DefaultTolerance)
        {
            var matrix = SparseSkewSymmetricMatrix.FromBivector(this, tolerance);
            (matrix, var hhVectors) = matrix.ToTridiagonal(tolerance);

            var tridiagonalBivector = matrix.ToBivector(Processor, tolerance);
            var householderVectors = hhVectors.Select(Processor.Vector).ToArray();
            
            return (tridiagonalBivector, householderVectors);
        }
        
        /// <summary>
        /// Reduce bivector to tridiagonal form using Householder reflections
        /// via matrix operations
        /// </summary>
        /// <returns>Tuple of (tridiagonal bivector, accumulated versor)</returns>
        public (XGaFloat64Bivector tridiagonalBivector, IReadOnlyList<XGaFloat64Vector> householderVectors) ToTridiagonalViaMatrix(double tolerance = Float64Utils.DefaultTolerance)
        {
            // Convert bivector to matrix for Householder reduction
            var reductionResults = 
                ToSkewSymmetricMatrix(VSpaceDimensions)
                    .GetHouseholderReduction(tolerance);
            
            // Convert back to bivector representation
            var tridiagonalBivector = 
                Processor.MatrixToBivector(reductionResults.ReducedMatrix, tolerance);

            var householderVectors = 
                reductionResults.GetHouseholderXGaVectors(Processor).ToArray();

            return (tridiagonalBivector, householderVectors);
        }

        

    }
}

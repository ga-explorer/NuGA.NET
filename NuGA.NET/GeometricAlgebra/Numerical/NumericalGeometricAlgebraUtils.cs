using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Matrices;
using NuGA.NET.Matrices.Orthogonal;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Random;

namespace NuGA.NET.GeometricAlgebra.Numerical
{
    /// <summary>
    /// Extension methods and helper functions for numerical geometric algebra operations.
    /// </summary>
    public static class NumericalGeometricAlgebraUtils
    {
        /// <summary>
        /// Convert orthogonal matrix to rotor representation (when possible)
        /// </summary>
        /// <param name="matrix">Orthogonal matrix</param>
        /// <param name="tolerance">Numerical tolerance</param>
        /// <returns>Rotor representation</returns>
        public static XGaFloat64Multivector OrthogonalMatrixToVersor(this Matrix<double> matrix, double tolerance = Float64Utils.DefaultTolerance)
        {
            var result =
                matrix.GetHouseholderFactorization(tolerance);

            Debug.Assert(result.IsOrthogonal());

            return result.GetHouseholderVersor(
                XGaFloat64Processor.Euclidean
            );

            //// For simplicity, we'll use the exponential form for small rotations
            //// In practice, this would use more sophisticated algorithms like Quaternion extraction
            //var n = matrix.GetLength(0);

            //// Extract the skew-symmetric part: (M - M^T) / 2
            //// Convert skew-symmetric part to bivector
            //var composer = processor.CreateBivectorComposer();
            //for (var i = 0; i < n; i++)
            //for (var j = i + 1; j < n; j++)
            //{
            //    var skewPart = (matrix[i, j] - matrix[j, i]) / 2.0;

            //    if (Math.Abs(skewPart) < tolerance) continue;

            //    composer.AddBivectorTerm(i, j, skewPart);
            //}

            //var bivector = composer.GetBivector();

            //// For small angles, exp(B/2) ≈ 1 + B/2
            //var halfBivector = bivector.Times(0.5);
            //return processor.ScalarOne.Add(halfBivector);
        }

        /// <summary>
        /// Convert a versor to its corresponding orthogonal matrix representation
        /// </summary>
        /// <param name="versor">Rotor/versor multivector</param>
        /// <param name="dimensions">Vector space dimensions</param>
        /// <param name="tolerance">Numerical tolerance</param>
        /// <returns>Orthogonal matrix representation</returns>
        public static Matrix<double> VersorToMatrix(this XGaFloat64Multivector versor, int dimensions, double tolerance = Float64Utils.DefaultTolerance)
        {
            // Check if rotor is approximately identity (scalar part ≈ 1, other parts ≈ 0)
            var scalarPart = versor.GetScalarPart().ScalarValue;
            var nonScalarNorm = versor.Subtract(versor.GetScalarPart()).EMagnitude();
            
            if (Math.Abs(scalarPart - 1.0) < tolerance && nonScalarNorm < tolerance)
                return DenseMatrix.CreateIdentity(dimensions);

            var isEven = versor.GetMaxGrade().IsEven();
            var matrix = DenseMatrix.Create(dimensions, dimensions, 0);
            
            // Apply rotor to each basis vector and extract coordinates
            var processor = versor.Processor;
            var versorInv = versor.EVersorInverse();
            for (var i = 0; i < dimensions; i++)
            {
                var basisVector = processor.VectorTerm(i);
                var transformedVector = 
                    versor.Gp(basisVector).Gp(versorInv).GetVectorPart();
                
                // Extract vector part and get coefficients
                foreach (var (id, scalar) in transformedVector)
                {
                    var j = id.FirstIndex;
                    
                    matrix[i, j] = isEven ? scalar : -scalar;
                }
            }
            
            return matrix;
        }


        /// <summary>
        /// Gets the vector.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Vector GetXGaVector(this Random randGen, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            return randGen.GetXGaVector(
                XGaFloat64EuclideanProcessor.Instance,
                vSpaceDimensions, 
                minValue, 
                maxValue
            );
        }
        
        /// <summary>
        /// Gets the vector.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Vector GetXGaVector(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            return processor.Vector(
                randGen.GetFloat64Array1D(
                    vSpaceDimensions, 
                    minValue, 
                    maxValue
                )
            );
        }


        /// <summary>
        /// Gets the bivector.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivector(this Random randGen, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            return randGen.GetXGaBivector(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                minValue, 
                maxValue
            );
        }
        
        /// <summary>
        /// Gets the bivector.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivector(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var n = vSpaceDimensions * (vSpaceDimensions - 1) / 2;

            return processor.Bivector(
                randGen.GetFloat64Array1D(n, minValue, maxValue)
            );
        }


        /// <summary>
        /// Gets the bivector sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorSparse(this Random randGen, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var n = vSpaceDimensions * (vSpaceDimensions - 1) / 2;
            var termCount = randGen.GetInt32(1, n);

            return randGen.GetXGaBivectorSparse(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                termCount, 
                minValue, 
                maxValue
            );
        }
        
        /// <summary>
        /// Gets the bivector sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorSparse(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var n = vSpaceDimensions * (vSpaceDimensions - 1) / 2;
            var termCount = randGen.GetInt32(1, n);

            return randGen.GetXGaBivectorSparse(
                processor, 
                vSpaceDimensions, 
                termCount, 
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="termCount">The term count.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorSparse(this Random randGen, int vSpaceDimensions, int termCount, double minValue = -1d, double maxValue = -1d)
        {
            return randGen.GetXGaBivectorSparse(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                termCount, 
                minValue, 
                maxValue
            );
        }
        
        /// <summary>
        /// Gets the bivector sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="termCount">The term count.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorSparse(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, int termCount, double minValue = -1d, double maxValue = -1d)
        {
            var n = vSpaceDimensions * (vSpaceDimensions - 1) / 2;
            var k = Math.Min(n, termCount);

            var indexList =
                randGen
                    .GetDistinctIndices(
                        k,
                        n
                    ).Select(
                        i => i.BasisBivectorIndexToId()
                    ).ToDictionary(
                        i => i, 
                        _ => randGen.GetFloat64(minValue, maxValue)
                    );
            
            return processor.Bivector(indexList);
        }


        /// <summary>
        /// Gets the bivector tridiagonal.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector tridiagonal.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorTridiagonal(this Random randGen, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            return randGen.GetXGaBivectorTridiagonal(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector tridiagonal.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector tridiagonal.</returns>
        public static XGaFloat64Bivector GetXGaBivectorTridiagonal(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var composer = processor.CreateBivectorComposer();

            for (var i = 0; i < vSpaceDimensions - 1; i++)
                composer.SetBivectorTerm(
                    i, 
                    i + 1, 
                    randGen.GetFloat64(minValue, maxValue)
                );

            return composer.GetBivector();
        }

        
        /// <summary>
        /// Gets the bivector tridiagonal sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector tridiagonal sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorTridiagonalSparse(this Random randGen, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var termCount = randGen.GetInt32(1, vSpaceDimensions - 1);
            
            return randGen.GetXGaBivectorTridiagonalSparse(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                termCount,
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector tridiagonal sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector tridiagonal sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorTridiagonalSparse(this Random randGen, int vSpaceDimensions, XGaFloat64Processor processor, double minValue = -1d, double maxValue = -1d)
        {
            var termCount = randGen.GetInt32(1, vSpaceDimensions - 1);
            
            return randGen.GetXGaBivectorTridiagonalSparse(
                processor, 
                vSpaceDimensions, 
                termCount,
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector tridiagonal sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="termCount">The term count.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector tridiagonal sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorTridiagonalSparse(this Random randGen, int vSpaceDimensions, int termCount, double minValue = -1d, double maxValue = -1d)
        {
            return randGen.GetXGaBivectorTridiagonalSparse(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                termCount,
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector tridiagonal sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="termCount">The term count.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector tridiagonal sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorTridiagonalSparse(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, int termCount, double minValue = -1d, double maxValue = -1d)
        {
            var k = Math.Min(vSpaceDimensions - 2, termCount);

            var indexList =
                randGen
                    .GetDistinctIndices(
                        k,
                        vSpaceDimensions - 1
                    ).Select(
                        i => IndexSet.Pair(i, i + 1)
                    ).ToDictionary(
                        i => i, 
                        _ => randGen.GetFloat64(minValue, maxValue)
                    );
            
            return processor.Bivector(indexList);
        }
        
        
        /// <summary>
        /// Gets the bivector canonical.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector canonical.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorCanonical(this Random randGen, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            return randGen.GetXGaBivectorCanonical(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector canonical.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector canonical.</returns>
        public static XGaFloat64Bivector GetXGaBivectorCanonical(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var composer = processor.CreateBivectorComposer();

            var n = vSpaceDimensions ^ 1;
            for (var i = 0; i < n; i += 2)
                composer.SetBivectorTerm(
                    i, 
                    i + 1, 
                    randGen.GetFloat64(minValue, maxValue)
                );

            return composer.GetBivector();
        }

        
        /// <summary>
        /// Gets the bivector canonical sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector canonical sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorCanonicalSparse(this Random randGen, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var termCount = randGen.GetInt32(1, vSpaceDimensions >> 1);

            return randGen.GetXGaBivectorCanonicalSparse(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                termCount,
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector canonical sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector canonical sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorCanonicalSparse(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, double minValue = -1d, double maxValue = -1d)
        {
            var termCount = randGen.GetInt32(1, vSpaceDimensions >> 1);

            return randGen.GetXGaBivectorCanonicalSparse(
                processor, 
                vSpaceDimensions, 
                termCount,
                minValue, 
                maxValue
            );
        }
        
        /// <summary>
        /// Gets the bivector canonical sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="termCount">The term count.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector canonical sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorCanonicalSparse(this Random randGen, int vSpaceDimensions, int termCount, double minValue = -1d, double maxValue = -1d)
        {
            return randGen.GetXGaBivectorCanonicalSparse(
                XGaFloat64EuclideanProcessor.Instance, 
                vSpaceDimensions, 
                termCount,
                minValue, 
                maxValue
            );
        }

        /// <summary>
        /// Gets the bivector canonical sparse.
        /// </summary>
        /// <param name="randGen">The rand gen.</param>
        /// <param name="processor">The geometric algebra processor (defines the metric).</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="termCount">The term count.</param>
        /// <param name="minValue">The min value.</param>
        /// <param name="maxValue">The max value.</param>
        /// <returns>The bivector canonical sparse.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Bivector GetXGaBivectorCanonicalSparse(this Random randGen, XGaFloat64Processor processor, int vSpaceDimensions, int termCount, double minValue = -1d, double maxValue = -1d)
        {
            var n = (vSpaceDimensions >> 1) - 1;
            var k = Math.Min(n, termCount);

            var indexList =
                randGen
                    .GetDistinctIndices(
                        k,
                        n + 1
                    ).Select(
                        i => IndexSet.Pair(2 * i, 2 * i + 1)
                    ).ToDictionary(
                        i => i, 
                        _ => randGen.GetFloat64(minValue, maxValue)
                    );
            
            return processor.Bivector(indexList);
        }

    }
}

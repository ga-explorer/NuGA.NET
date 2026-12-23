using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors
{
    public abstract partial class XGaFloat64Multivector
    {
        /// <summary>
        /// Simplify the storage of this multivector
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        public abstract XGaFloat64Multivector Simplify();

        /// <summary>
        /// Removes the small terms.
        /// </summary>
        /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar s => s,
        //        XGaFloat64Vector v => v.RemoveSmallTerms(tolerance),
        //        XGaFloat64Bivector bv => bv.RemoveSmallTerms(tolerance),
        //        XGaFloat64HigherKVector kv => kv.RemoveSmallTerms(tolerance),
        //        XGaFloat64GradedMultivector mv1 => mv1.RemoveSmallTerms(tolerance),
        //        XGaFloat64UniformMultivector mv1 => mv1.RemoveSmallTerms(tolerance),
        //        _ => throw new InvalidOperationException()
        //    };
        //}


        /// <summary>
        /// Maps the scalars.
        /// </summary>
        /// <param name="scalarMapping">The function applied to each scalar coefficient.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector MapScalars(Func<double, double> scalarMapping)
        {
            return this switch
            {
                XGaFloat64Scalar s => s.MapScalar(scalarMapping),
                XGaFloat64Vector v => v.MapScalars(scalarMapping),
                XGaFloat64Bivector bv => bv.MapScalars(scalarMapping),
                XGaFloat64HigherKVector kv => kv.MapScalars(scalarMapping),
                XGaFloat64GradedMultivector mv1 => mv1.MapScalars(scalarMapping),

                _ => Processor
                    .CreateMultivectorComposer()
                    .AddTerms(
                        IdScalarPairs.Select(
                            term => new KeyValuePair<IndexSet, double>(
                                term.Key,
                                scalarMapping(term.Value)
                            )
                        )
                    ).GetMultivector()
            };
        }

        /// <summary>
        /// Maps the scalars.
        /// </summary>
        /// <param name="scalarMapping">The function applied to each scalar coefficient.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector MapScalars(Func<IndexSet, double, double> scalarMapping)
        {
            return this switch
            {
                XGaFloat64Scalar s => s.MapScalar(scalarMapping),
                XGaFloat64Vector v => v.MapScalars(scalarMapping),
                XGaFloat64Bivector bv => bv.MapScalars(scalarMapping),
                XGaFloat64HigherKVector kv => kv.MapScalars(scalarMapping),
                XGaFloat64GradedMultivector mv1 => mv1.MapScalars(scalarMapping),

                _ => Processor
                    .CreateMultivectorComposer()
                    .AddTerms(
                        IdScalarPairs.Select(
                            term => new KeyValuePair<IndexSet, double>(
                                term.Key,
                                scalarMapping(term.Key, term.Value)
                            )
                        )
                    ).GetMultivector()
            };
        }


        /// <summary>
        /// Maps the basis blades.
        /// </summary>
        /// <param name="basisMapping">The basis mapping.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector MapBasisBlades(Func<IndexSet, IndexSet> basisMapping)
        {
            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key),
                        term.Value
                    )
                );

            return Processor
                .CreateMultivectorComposer()
                .AddTerms(termList)
                .GetMultivector();
        }

        /// <summary>
        /// Maps the basis blades.
        /// </summary>
        /// <param name="basisMapping">The basis mapping.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector MapBasisBlades(Func<IndexSet, double, IndexSet> basisMapping)
        {
            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key, term.Value),
                        term.Value
                    )
                );

            return Processor
                .CreateMultivectorComposer()
                .AddTerms(termList)
                .GetMultivector();
        }


        /// <summary>
        /// Maps the terms.
        /// </summary>
        /// <param name="termMapping">The term mapping.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector MapTerms(Func<IndexSet, double, KeyValuePair<IndexSet, double>> termMapping)
        {
            var termList =
                IdScalarPairs.Select(
                    term =>
                        termMapping(term.Key, term.Value)
                );

            return Processor
                .CreateMultivectorComposer()
                .AddTerms(termList)
                .GetMultivector();
        }
        

        /// <summary>
        /// Returns this object viewed as a scalar (no copy is made when possible).
        /// </summary>
        /// <returns>The scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar AsScalar()
        {
            return (XGaFloat64Scalar)this;
        }

        /// <summary>
        /// Returns this object viewed as a vector (no copy is made when possible).
        /// </summary>
        /// <returns>The vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector AsVector()
        {
            return (XGaFloat64Vector)this;
        }

        /// <summary>
        /// Returns this object viewed as a bivector (no copy is made when possible).
        /// </summary>
        /// <returns>The bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector AsBivector()
        {
            return (XGaFloat64Bivector)this;
        }

        /// <summary>
        /// Returns this object viewed as a higher k-vector (no copy is made when possible).
        /// </summary>
        /// <returns>The higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector AsHigherKVector()
        {
            return (XGaFloat64HigherKVector)this;
        }

        /// <summary>
        /// Returns this object viewed as a k-vector (no copy is made when possible).
        /// </summary>
        /// <returns>The k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector AsKVector()
        {
            return (XGaFloat64KVector)this;
        }

        /// <summary>
        /// Returns this object viewed as a graded multivector (no copy is made when possible).
        /// </summary>
        /// <returns>The graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector AsGradedMultivector()
        {
            return (XGaFloat64GradedMultivector)this;
        }

        /// <summary>
        /// Returns this object viewed as an uniform multivector (no copy is made when possible).
        /// </summary>
        /// <returns>The uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector AsUniformMultivector()
        {
            return (XGaFloat64UniformMultivector)this;
        }

        /// <summary>
        /// Computes the multivector to linear vector. The scalar of each basis blade is stored at the
        /// index given by the bit pattern of the basis blade ID (the same order used by the
        /// multivector map matrices), so terms of different grades never collide.
        /// </summary>
        /// <returns>The resulting linear vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public LinFloat64Vector MultivectorToLinVector()
        {
            var indexScalarDictionary =
                IdScalarPairs.ToDictionary(
                    p => p.Key.ToInt32(),
                    p => p.Value
                );

            return indexScalarDictionary.ToLinVector();
        }


        /// <summary>
        /// Converts this object to a graded multivector.
        /// </summary>
        /// <returns>The graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector ToGradedMultivector()
        {
            return IsZero
                ? Processor.GradedMultivectorZero
                : this switch
                {
                    XGaFloat64GradedMultivector gmv => gmv,

                    XGaFloat64Scalar s => Processor.GradedMultivector(
                        IndexSet.EmptySet, 
                        s.ScalarValue
                    ),

                    XGaFloat64KVector kv => new XGaFloat64GradedMultivector(
                        Processor,
                        new SingleItemDictionary<int, XGaFloat64KVector>(kv.Grade, kv)
                    ),

                    _ => Processor
                        .CreateMultivectorComposer()
                        .SetMultivector(this)
                        .GetGradedMultivector()
                };
        }

        /// <summary>
        /// Converts this object to an uniform multivector.
        /// </summary>
        /// <returns>The uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector ToUniformMultivector()
        {
            return IsZero
                ? Processor.UniformMultivectorZero
                : this switch
                {
                    XGaFloat64UniformMultivector umv => umv,

                    XGaFloat64Scalar s => Processor.UniformMultivector(
                        IndexSet.EmptySet, 
                        s.ScalarValue
                    ),

                    _ => Processor
                        .CreateUniformComposer()
                        .SetMultivector(this)
                        .GetUniformMultivector()
                };
        }


        /// <summary>
        /// Computes the vector part to vector 2D.
        /// </summary>
        /// <returns>The resulting linear vector 2D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public LinFloat64Vector2D VectorPartToVector2D()
        {
            return LinFloat64Vector2D.Create(Scalar(0), Scalar(1));
        }

        /// <summary>
        /// Computes the vector part to vector 3D.
        /// </summary>
        /// <returns>The resulting linear vector 3D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public LinFloat64Vector3D VectorPartToVector3D()
        {
            return LinFloat64Vector3D.Create(Scalar(0), Scalar(1), Scalar(2));
        }

        /// <summary>
        /// Computes the vector part to vector 4D.
        /// </summary>
        /// <returns>The resulting linear vector 4D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public LinFloat64Vector4D VectorPartToVector4D()
        {
            return LinFloat64Vector4D.Create(Scalar(0), Scalar(1), Scalar(2), Scalar(3));
        }

        
        /// <summary>
        /// Computes the multivector to array 1D.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public double[] MultivectorToArray1D()
        {
            if (VSpaceDimensions > 31)
                throw new InvalidOperationException();

            return MultivectorToArray1D(1 << VSpaceDimensions);
        }

        /// <summary>
        /// Computes the multivector to array 1D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[] MultivectorToArray1D(int arraySize)
        {
            if (VSpaceDimensions > 31 || arraySize < (1 << VSpaceDimensions))
                throw new InvalidOperationException();

            var array = new double[arraySize];

            foreach (var (index, scalar) in GetMultivectorArrayItems())
                array[index] = scalar;

            return array;
        }

        /// <summary>
        /// Computes the scalar plus bivector to array 2D.
        /// </summary>
        /// <returns>The resulting double.</returns>
        public double[,] ScalarPlusBivectorToArray2D()
        {
            var array = GetBivectorPart().BivectorToArray2D();
            var scalar = Scalar();

            var arraySize = array.GetLength(0);
            for (var i = 0; i < arraySize; i++)
            {
                var signature = Processor.Signature(i);

                if (signature.IsZero) continue;

                array[i, i] = signature.IsPositive
                    ? scalar
                    : -scalar;
            }

            return array;
        }

        /// <summary>
        /// Computes the scalar plus bivector to array 2D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[,] ScalarPlusBivectorToArray2D(int arraySize)
        {
            var array = GetBivectorPart().BivectorToArray2D(arraySize);
            var scalar = Scalar();

            for (var i = 0; i < arraySize; i++)
            {
                var signature = Processor.Signature(i);

                if (signature.IsZero) continue;

                array[i, i] = signature.IsPositive
                    ? scalar
                    : -scalar;
            }

            return array;
        }


        /// <summary>
        /// Computes the multivector to math net vector.
        /// </summary>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Vector<double> MultivectorToMathNetVector()
        {
            if (VSpaceDimensions > 31)
                throw new InvalidOperationException();

            return MultivectorToToMathNetVector(1 << VSpaceDimensions);
        }

        /// <summary>
        /// Computes the multivector to to math net vector.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting vector.</returns>
        public Vector<double> MultivectorToToMathNetVector(int size)
        {
            if (VSpaceDimensions > 31 || size < (1 << VSpaceDimensions))
                throw new InvalidOperationException();

            var vector = SparseVector.Create(size, 0);

            foreach (var (index, scalar) in GetMultivectorArrayItems())
                vector.At((int)index, scalar);

            return vector;
        }

        /// <summary>
        /// Computes the multivector to matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> MultivectorToMatrix(int vSpaceDimensions)
        {
            return LeftGpMapMatrix(vSpaceDimensions);
        }

        /// <summary>
        /// Computes the scalar plus bivector to matrix.
        /// </summary>
        /// <returns>The resulting matrix.</returns>
        public Matrix<double> ScalarPlusBivectorToMatrix()
        {
            var array = GetBivectorPart().ToSkewSymmetricMatrix();
            var scalar = Scalar();

            var size = array.RowCount;
            for (var i = 0; i < size; i++)
            {
                var signature = Processor.Signature(i);

                if (signature.IsZero) continue;

                array[i, i] = signature.IsPositive
                    ? scalar
                    : -scalar;
            }

            return array;
        }

        /// <summary>
        /// Computes the scalar plus bivector to matrix.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting matrix.</returns>
        public Matrix<double> ScalarPlusBivectorToMatrix(int size)
        {
            var array = GetBivectorPart().ToSkewSymmetricMatrix(size);
            var scalar = Scalar();

            for (var i = 0; i < size; i++)
            {
                var signature = Processor.Signature(i);

                if (signature.IsZero) continue;

                array[i, i] = signature.IsPositive
                    ? scalar
                    : -scalar;
            }

            return array;
        }

    }

    public abstract partial class XGaFloat64KVector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector MapScalars(Func<double, double> scalarMapping)
        {
            return this switch
            {
                XGaFloat64Scalar s => s.MapScalar(scalarMapping),
                XGaFloat64Vector v => v.MapScalars(scalarMapping),
                XGaFloat64Bivector bv => bv.MapScalars(scalarMapping),
                XGaFloat64HigherKVector kv => kv.MapScalars(scalarMapping),
                _ => throw new InvalidOperationException()
            };
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector MapScalars(Func<IndexSet, double, double> scalarMapping)
        {
            return this switch
            {
                XGaFloat64Scalar s => s.MapScalar(scalarMapping),
                XGaFloat64Vector v => v.MapScalars(scalarMapping),
                XGaFloat64Bivector bv => bv.MapScalars(scalarMapping),
                XGaFloat64HigherKVector kv => kv.MapScalars(scalarMapping),
                _ => throw new InvalidOperationException()
            };
        }


        /// <summary>
        /// Computes the k-vector to array 1D.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public double[] KVectorToArray1D()
        {
            return KVectorToArray1D(
                (int)VSpaceDimensions.GetBinomialCoefficient(Grade)
            );
        }

        /// <summary>
        /// Computes the k-vector to array 1D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[] KVectorToArray1D(int arraySize)
        {
            var kvSpaceDimensions =
                (int)VSpaceDimensions.GetBinomialCoefficient(Grade);

            if (arraySize < kvSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[arraySize];

            foreach (var (index, scalar) in GetKVectorArrayItems().ToTuples())
                array[index] = scalar;

            return array;
        }
        

        /// <summary>
        /// Computes the k-vector to to math net vector.
        /// </summary>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Vector<double> KVectorToToMathNetVector()
        {
            return KVectorToToMathNetVector(
                (int)KvSpaceDimensions
            );
        }

        /// <summary>
        /// Computes the k-vector to to math net vector.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting vector.</returns>
        public Vector<double> KVectorToToMathNetVector(int size)
        {
            if ((ulong)size < KvSpaceDimensions)
                throw new InvalidOperationException();

            var array = SparseVector.Create(size, 0);

            foreach (var (index, scalar) in GetKVectorArrayItems())
                array.At((int)index, scalar);

            return array;
        }
    }

    public sealed partial class XGaFloat64Scalar
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Simplify()
        {
            return this;
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance)
        {
            var scalarThreshold =
                tolerance.Abs();// * Scalars.Max(s => s.Abs());

            return GetPart(s =>
                s <= -scalarThreshold || s >= scalarThreshold
            );
        }


        /// <summary>
        /// Maps the scalar.
        /// </summary>
        /// <param name="scalarMapping">The function applied to each scalar coefficient.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar MapScalar(Func<double, double> scalarMapping)
        {
            return IsZero
                ? this
                : new XGaFloat64Scalar(
                    Processor,
                    scalarMapping(ScalarValue)
                );
        }

        /// <summary>
        /// Maps the scalar.
        /// </summary>
        /// <param name="scalarMapping">The function applied to each scalar coefficient.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar MapScalar(Func<IndexSet, double, double> scalarMapping)
        {
            return IsZero
                ? this
                : new XGaFloat64Scalar(
                    Processor,
                    scalarMapping(
                        Metric.BasisScalarId(),
                        ScalarValue
                    )
                );
        }
        

        /// <summary>
        /// Converts this object to a scalar.
        /// </summary>
        /// <returns>The scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Float64Scalar ToScalar()
        {
            return Float64Scalar.Create(_scalar);
        }
    }

    public sealed partial class XGaFloat64Vector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Simplify()
        {
            return IsZero
                ? Processor.ScalarZero
                : this;
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance)
        {
            if (Count < 1) return this;

            var scalarThreshold =
                tolerance.Abs();// * Scalars.Max(s => s.Abs());

            return GetPart(s =>
                s <= -scalarThreshold || s >= scalarThreshold
            );
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector MapScalars(Func<double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Value)
                    )
                );

            return Processor
                .CreateVectorComposer()
                .SetTerms(termList)
                .GetVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector MapScalars(Func<IndexSet, double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Key, term.Value)
                    )
                );

            return Processor
                .CreateVectorComposer()
                .SetTerms(termList)
                .GetVector();
        }

        /// <summary>
        /// Maps the scalars.
        /// </summary>
        /// <param name="scalarMapping">The function applied to each scalar coefficient.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector MapScalars(Func<int, double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs
                    .Where(term => term.Key.Count == 1)
                    .Select(
                        term => new KeyValuePair<IndexSet, double>(
                            term.Key,
                            scalarMapping(term.Key.FirstIndex, term.Value)
                        )
                    );

            return Processor
                .CreateVectorComposer()
                .SetTerms(termList)
                .GetVector();
        }

        /// <summary>
        /// Maps the basis vectors.
        /// </summary>
        /// <param name="basisMapping">The basis mapping.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector MapBasisVectors(Func<int, int> basisMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key.FirstIndex).ToUnitIndexSet(),
                        term.Value
                    )
                );

            return Processor
                .CreateVectorComposer()
                .AddTerms(termList)
                .GetVector();
        }

        /// <summary>
        /// Maps the basis vectors.
        /// </summary>
        /// <param name="basisMapping">The basis mapping.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector MapBasisVectors(Func<int, double, int> basisMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key.FirstIndex, term.Value).ToUnitIndexSet(),
                        term.Value
                    )
                );

            return Processor
                .CreateVectorComposer()
                .AddTerms(termList)
                .GetVector();
        }

        /// <summary>
        /// Maps the terms.
        /// </summary>
        /// <param name="termMapping">The term mapping.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector MapTerms(Func<int, double, KeyValuePair<int, double>> termMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term =>
                    {
                        var (index, scalar) = termMapping(term.Key.FirstIndex, term.Value);

                        return new KeyValuePair<IndexSet, double>(
                            index.ToUnitIndexSet(),
                            scalar
                        );
                    }
                );

            return Processor
                .CreateVectorComposer()
                .AddTerms(termList)
                .GetVector();
        }
        
        
        /// <summary>
        /// Computes the vector to math net vector.
        /// </summary>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Vector<double> VectorToMathNetVector()
        {
            return VectorToSparseMathNetVector(VSpaceDimensions);
        }
        
        /// <summary>
        /// Computes the vector to sparse math net vector.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting vector.</returns>
        public Vector<double> VectorToSparseMathNetVector(int size)
        {
            if (size < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = SparseVector.Create(size, 0);

            foreach (var (id, scalar) in IdScalarPairs)
                array.At(id.FirstIndex, scalar);

            return array;
        }
        
        /// <summary>
        /// Computes the vector to dense math net vector.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting vector.</returns>
        public Vector<double> VectorToDenseMathNetVector(int size)
        {
            if (size < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = DenseVector.Create(size, 0);

            foreach (var (id, scalar) in IdScalarPairs)
                array.At(id.FirstIndex, scalar);

            return array;
        }

        /// <summary>
        /// Computes the vector to dense row matrix.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting matrix.</returns>
        public Matrix VectorToDenseRowMatrix(int size)
        {
            if (size < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[1, size];

            foreach (var (id, scalar) in IdScalarPairs)
                array[0, id.FirstIndex] = scalar;

            return array.ToMathNetDenseMatrix();
        }
        
        /// <summary>
        /// Computes the vector to dense column matrix.
        /// </summary>
        /// <param name="size">The size.</param>
        /// <returns>The resulting matrix.</returns>
        public Matrix VectorToDenseColumnMatrix(int size)
        {
            if (size < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[size, 1];

            foreach (var (id, scalar) in IdScalarPairs)
                array[id.FirstIndex, 0] = scalar;

            return array.ToMathNetDenseMatrix();
        }


        /// <summary>
        /// Converts this object to a vector 2D.
        /// </summary>
        /// <returns>The vector 2D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public LinFloat64Vector2D ToVector2D()
        {
            return LinFloat64Vector2D.Create(
                (Float64Scalar)Scalar(0),
                (Float64Scalar)Scalar(1)
            );
        }

        /// <summary>
        /// Converts this object to a vector 3D.
        /// </summary>
        /// <returns>The vector 3D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public LinFloat64Vector3D ToVector3D()
        {
            return LinFloat64Vector3D.Create(
                Scalar(0),
                Scalar(1),
                Scalar(2)
            );
        }

        /// <summary>
        /// Converts this object to a linear vector.
        /// </summary>
        /// <returns>The linear vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public LinFloat64Vector ToLinVector()
        {
            var indexScalarDictionary = this.ToDictionary(
                p => p.Key.FirstIndex,
                p => p.Value
            );

            return indexScalarDictionary.ToLinVector();
        }


        /// <summary>
        /// Computes the vector to array 1D.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public double[] VectorToArray1D()
        {
            return VectorToArray1D(VSpaceDimensions);
        }
        
        /// <summary>
        /// Computes the vector to array 1D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[] VectorToArray1D(int arraySize)
        {
            if (arraySize < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[arraySize];

            foreach (var (id, scalar) in IdScalarTuples)
                array[id.FirstIndex] = scalar;

            return array;
        }

        
        /// <summary>
        /// Computes the vector to row array 2D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[,] VectorToRowArray2D(int arraySize)
        {
            if (arraySize < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[1, arraySize];

            foreach (var (id, scalar) in IdScalarTuples)
                array[0, id.FirstIndex] = scalar;

            return array;
        }

        
        /// <summary>
        /// Computes the vector to column array 2D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[,] VectorToColumnArray2D(int arraySize)
        {
            if (arraySize < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[arraySize, 1];

            foreach (var (id, scalar) in IdScalarTuples)
                array[id.FirstIndex, 0] = scalar;

            return array;
        }


        
    }

    public sealed partial class XGaFloat64Bivector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Simplify()
        {
            return IsZero
                ? Processor.ScalarZero
                : this;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance)
        {
            if (Count < 1) return this;

            var scalarThreshold =
                tolerance.Abs();// * Scalars.Max(s => s.Abs());

            return GetPart(s =>
                s <= -scalarThreshold || s >= scalarThreshold
            );
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector MapScalars(Func<double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Value)
                    )
                );

            return Processor
                .CreateBivectorComposer()
                .SetTerms(termList)
                .GetBivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector MapScalars(Func<IndexSet, double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Key, term.Value)
                    )
                );

            return Processor
                .CreateBivectorComposer()
                .SetTerms(termList)
                .GetBivector();
        }

        /// <summary>
        /// Maps the scalars.
        /// </summary>
        /// <param name="scalarMapping">The function applied to each scalar coefficient.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector MapScalars(Func<int, int, double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs
                    .Where(term => term.Key.Count == 2)
                    .Select(
                        term => new KeyValuePair<IndexSet, double>(
                            term.Key,
                            scalarMapping(term.Key.FirstIndex, term.Key.LastIndex, term.Value)
                        )
                    );

            return Processor
                .CreateBivectorComposer()
                .SetTerms(termList)
                .GetBivector();
        }

        /// <summary>
        /// Maps the basis bivectors.
        /// </summary>
        /// <param name="basisMapping">The basis mapping.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector MapBasisBivectors(Func<int, int, IPair<int>> basisMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key.FirstIndex, term.Key.LastIndex).ToPairIndexSet(),
                        term.Value
                    )
                );

            return Processor
                .CreateBivectorComposer()
                .AddTerms(termList)
                .GetBivector();
        }

        /// <summary>
        /// Maps the basis bivectors.
        /// </summary>
        /// <param name="basisMapping">The basis mapping.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector MapBasisBivectors(Func<int, int, double, IPair<int>> basisMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key.FirstIndex, term.Key.LastIndex, term.Value).ToPairIndexSet(),
                        term.Value
                    )
                );

            return Processor
                .CreateBivectorComposer()
                .AddTerms(termList)
                .GetBivector();
        }

        /// <summary>
        /// Maps the terms.
        /// </summary>
        /// <param name="termMapping">The term mapping.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector MapTerms(Func<int, int, double, KeyValuePair<IPair<int>, double>> termMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term =>
                    {
                        var (indexPair, scalar) = termMapping(
                            term.Key.FirstIndex,
                            term.Key.LastIndex,
                            term.Value
                        );

                        return new KeyValuePair<IndexSet, double>(
                            indexPair.ToPairIndexSet(),
                            scalar
                        );
                    }
                );

            return Processor
                .CreateBivectorComposer()
                .AddTerms(termList)
                .GetBivector();
        }
        
        
        /// <summary>
        /// Computes the bivector to array 1D.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public double[] BivectorToArray1D()
        {
            return BivectorToArray1D((int) KvSpaceDimensions);
        }

        /// <summary>
        /// Computes the bivector to array 1D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[] BivectorToArray1D(int arraySize)
        {
            if ((ulong)arraySize < KvSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[arraySize];

            foreach (var (id, scalar) in IdScalarTuples)
            {
                var index1 = id.FirstIndex;
                var index2 = id.LastIndex;

                var index = (int)BinaryCombinationsUtilsUInt64.CombinadicToIndex(index1, index2);

                array[index] = scalar;
            }

            return array;
        }

        /// <summary>
        /// Computes the bivector to array 2D.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public double[,] BivectorToArray2D()
        {
            return BivectorToArray2D(VSpaceDimensions);
        }

        /// <summary>
        /// Computes the bivector to array 2D.
        /// </summary>
        /// <param name="arraySize">The array size.</param>
        /// <returns>The resulting double.</returns>
        public double[,] BivectorToArray2D(int arraySize)
        {
            if (arraySize < VSpaceDimensions)
                throw new InvalidOperationException();

            var array = new double[arraySize, arraySize];

            foreach (var (id, scalar) in IdScalarTuples)
            {
                var index1 = id.FirstIndex;
                var index2 = id.LastIndex;

                array[index1, index2] = scalar;
                array[index2, index1] = -scalar;
            }

            return array;
        }
    }

    public sealed partial class XGaFloat64HigherKVector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Simplify()
        {
            return IsZero
                ? Processor.ScalarZero
                : this;
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance)
        {
            if (Count < 1) return this;

            var scalarThreshold =
                tolerance.Abs();// * Scalars.Max(s => s.Abs());

            return GetPart(s =>
                s <= -scalarThreshold || s >= scalarThreshold
            );
        }

        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector MapScalars(Func<double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Value)
                    )
                );

            return Processor
                .CreateKVectorComposer(Grade)
                .SetTerms(termList)
                .GetHigherKVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector MapScalars(Func<IndexSet, double, double> scalarMapping)
        {
            if (IsZero) return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Key, term.Value)
                    )
                );

            return Processor
                .CreateKVectorComposer(Grade)
                .SetTerms(termList)
                .GetHigherKVector();
        }
    }

    public sealed partial class XGaFloat64GradedMultivector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Simplify()
        {
            return KVectorCount switch
            {
                0 => Processor.ScalarZero,
                1 => _gradeKVectorDictionary.Values.First().Simplify(),
                _ => this
            };
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64GradedMultivector RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance)
        {
            if (Count < 1) return this;

            var scalarThreshold =
                tolerance.Abs();// * Scalars.Max(s => s.Abs());

            return GetPart(s => 
                s <= -scalarThreshold || s >= scalarThreshold
            );
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector MapScalars(Func<double, double> scalarMapping)
        {
            if (_gradeKVectorDictionary.Count == 1)
                return _gradeKVectorDictionary
                    .Values
                    .First()
                    .MapScalars(scalarMapping);

            return IsZero
                ? this
                : MapKVectorsSimplify(kv => kv.MapScalars(scalarMapping));
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector MapScalars(Func<IndexSet, double, double> scalarMapping)
        {
            if (_gradeKVectorDictionary.Count == 1)
                return _gradeKVectorDictionary
                    .Values
                    .First()
                    .MapScalars(scalarMapping);

            return IsZero
                ? Processor.ScalarZero
                : MapKVectorsSimplify(kv => kv.MapScalars(scalarMapping));
        }


        /// <summary>
        /// Maps the k-vector pairs.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting i enumerable.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public IEnumerable<XGaFloat64KVector> MapKVectorPairs(IEnumerable<XGaFloat64KVector> mv2, Func<XGaFloat64KVector, XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            foreach (var kv2 in mv2)
                foreach (var kv1 in _gradeKVectorDictionary.Values)
                    yield return kVectorMapping(kv1, kv2);
        }

        /// <summary>
        /// Maps the k-vector pairs.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <param name="pairFilter">The pair filter.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting i enumerable.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public IEnumerable<XGaFloat64KVector> MapKVectorPairs(IEnumerable<XGaFloat64KVector> mv2, Func<XGaFloat64KVector, XGaFloat64KVector, bool> pairFilter, Func<XGaFloat64KVector, XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            foreach (var kv2 in mv2)
                foreach (var kv1 in _gradeKVectorDictionary.Values)
                    if (pairFilter(kv1, kv2))
                        yield return kVectorMapping(kv1, kv2);
        }


        /// <summary>
        /// Maps the k-vectors.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector MapKVectors(IEnumerable<XGaFloat64KVector> mv2, Func<XGaFloat64KVector, XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.GradedMultivectorFromSum(
                MapKVectorPairs(mv2, kVectorMapping)
            );
        }

        /// <summary>
        /// Maps the k-vectors.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <param name="pairFilter">The pair filter.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector MapKVectors(IEnumerable<XGaFloat64KVector> mv2, Func<XGaFloat64KVector, XGaFloat64KVector, bool> pairFilter, Func<XGaFloat64KVector, XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.GradedMultivectorFromSum(
                MapKVectorPairs(mv2, pairFilter, kVectorMapping)
            );
        }

        /// <summary>
        /// Maps the k-vectors.
        /// </summary>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector MapKVectors(Func<XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.GradedMultivectorFromSum(
                _gradeKVectorDictionary.Values.Select(kVectorMapping)
            );
        }

        /// <summary>
        /// Maps the k-vectors.
        /// </summary>
        /// <param name="kVectorFilter">The k-vector filter.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector MapKVectors(Func<XGaFloat64KVector, bool> kVectorFilter, Func<XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.GradedMultivectorFromSum(
                _gradeKVectorDictionary.Values.Where(kVectorFilter).Select(kVectorMapping)
            );
        }


        /// <summary>
        /// Maps the k-vectors simplify.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector MapKVectorsSimplify(IEnumerable<XGaFloat64KVector> mv2, Func<XGaFloat64KVector, XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.MultivectorFromSum(
                MapKVectorPairs(mv2, kVectorMapping)
            );
        }

        /// <summary>
        /// Maps the k-vectors simplify.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <param name="pairFilter">The pair filter.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector MapKVectorsSimplify(IEnumerable<XGaFloat64KVector> mv2, Func<XGaFloat64KVector, XGaFloat64KVector, bool> pairFilter, Func<XGaFloat64KVector, XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.MultivectorFromSum(
                MapKVectorPairs(mv2, pairFilter, kVectorMapping)
            );
        }

        /// <summary>
        /// Maps the k-vectors simplify.
        /// </summary>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector MapKVectorsSimplify(Func<XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.MultivectorFromSum(
                _gradeKVectorDictionary.Values.Select(kVectorMapping)
            );
        }

        /// <summary>
        /// Maps the k-vectors simplify.
        /// </summary>
        /// <param name="kVectorFilter">The k-vector filter.</param>
        /// <param name="kVectorMapping">The k-vector mapping.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector MapKVectorsSimplify(Func<XGaFloat64KVector, bool> kVectorFilter, Func<XGaFloat64KVector, XGaFloat64KVector> kVectorMapping)
        {
            return Processor.MultivectorFromSum(
                _gradeKVectorDictionary.Values.Where(kVectorFilter).Select(kVectorMapping)
            );
        }
    }

    public sealed partial class XGaFloat64UniformMultivector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Simplify()
        {
            return this;
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64UniformMultivector RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance)
        {
            if (Count < 1) return this;

            var scalarThreshold = 
                tolerance.Abs();// * Scalars.Max(s => s.Abs());

            return GetPart(s => 
                s <= -scalarThreshold || s >= scalarThreshold
            );
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64UniformMultivector MapScalars(Func<double, double> scalarMapping)
        {
            if (IsZero)
                return this;

            var idScalarPairs =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Value)
                    )
                );

            return Processor
                .CreateUniformComposer()
                .AddTerms(idScalarPairs)
                .GetUniformMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64UniformMultivector MapScalars(Func<IndexSet, double, double> scalarMapping)
        {
            if (IsZero)
                return this;

            var idScalarPairs =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        term.Key,
                        scalarMapping(term.Key, term.Value)
                    )
                );

            return Processor
                .CreateUniformComposer()
                .AddTerms(idScalarPairs)
                .GetUniformMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64UniformMultivector MapBasisBlades(Func<IndexSet, IndexSet> basisMapping)
        {
            if (IsZero)
                return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key),
                        term.Value
                    )
                );

            return Processor
                .CreateUniformComposer()
                .AddTerms(termList)
                .GetUniformMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64UniformMultivector MapBasisBlades(Func<IndexSet, double, IndexSet> basisMapping)
        {
            if (IsZero)
                return this;

            var termList =
                IdScalarPairs.Select(
                    term => new KeyValuePair<IndexSet, double>(
                        basisMapping(term.Key, term.Value),
                        term.Value
                    )
                );

            return Processor
                .CreateUniformComposer()
                .AddTerms(termList)
                .GetUniformMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64UniformMultivector MapTerms(Func<IndexSet, double, KeyValuePair<IndexSet, double>> termMapping)
        {
            if (IsZero)
                return this;

            var termList =
                IdScalarPairs.Select(
                    term =>
                        termMapping(term.Key, term.Value)
                );

            return Processor
                .CreateUniformComposer()
                .AddTerms(termList)
                .GetUniformMultivector();
        }
    }
}

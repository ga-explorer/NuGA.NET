using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Processors
{
    public partial class XGaFloat64Processor
    {
        /// <summary>
        /// Creates the scalar composer.
        /// </summary>
        /// <returns>The scalar composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer CreateScalarComposer()
        {
            return new XGaFloat64KVectorComposer(this, 0);
        }

        /// <summary>
        /// Creates the vector composer.
        /// </summary>
        /// <returns>The vector composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer CreateVectorComposer()
        {
            return new XGaFloat64KVectorComposer(this, 1);
        }
        
        /// <summary>
        /// Creates the bivector composer.
        /// </summary>
        /// <returns>The bivector composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer CreateBivectorComposer()
        {
            return new XGaFloat64KVectorComposer(this, 2);
        }
        
        /// <summary>
        /// Creates the trivector composer.
        /// </summary>
        /// <returns>The trivector composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer CreateTrivectorComposer()
        {
            return new XGaFloat64KVectorComposer(this, 3);
        }

        /// <summary>
        /// Creates the k-vector composer.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <returns>The k-vector composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer CreateKVectorComposer(int grade)
        {
            return new XGaFloat64KVectorComposer(this, grade);
        }

        /// <summary>
        /// Creates the multivector composer.
        /// </summary>
        /// <returns>The multivector composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivectorComposer CreateMultivectorComposer()
        {
            return new XGaFloat64GradedMultivectorComposer(this);
        }

        /// <summary>
        /// This is kept for debugging and validation only.
        /// You should use CreateKVectorComposer\CreateMultivectorComposer
        /// </summary>
        /// <returns>The uniform composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivectorComposer CreateUniformComposer()
        {
            return new XGaFloat64UniformMultivectorComposer(this);
        }

        
        /// <summary>
        /// Computes the parse scalar.
        /// </summary>
        /// <param name="inputText">The input text.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ParseScalar(string inputText)
        {
            var composer = CreateScalarComposer();
            
            foreach (var (id, scalar) in inputText.ParseXGaTerms())
                composer.AddTerm(id, scalar);

            return composer.GetScalar();
        }
        
        /// <summary>
        /// Computes the parse vector.
        /// </summary>
        /// <param name="inputText">The input text.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector ParseVector(string inputText)
        {
            var composer = CreateVectorComposer();
            
            foreach (var (id, scalar) in inputText.ParseXGaTerms())
                composer.AddTerm(id, scalar);

            return composer.GetVector();
        }
        
        /// <summary>
        /// Computes the parse bivector.
        /// </summary>
        /// <param name="inputText">The input text.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector ParseBivector(string inputText)
        {
            var composer = CreateBivectorComposer();
            
            foreach (var (id, scalar) in inputText.ParseXGaTerms())
                composer.AddTerm(id, scalar);

            return composer.GetBivector();
        }
        
        /// <summary>
        /// Computes the parse trivector.
        /// </summary>
        /// <param name="inputText">The input text.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector ParseTrivector(string inputText)
        {
            var composer = CreateTrivectorComposer();
            
            foreach (var (id, scalar) in inputText.ParseXGaTerms())
                composer.AddTerm(id, scalar);

            return composer.GetHigherKVector();
        }
        
        /// <summary>
        /// Computes the parse k-vector.
        /// </summary>
        /// <param name="inputText">The input text.</param>
        /// <param name="grade">The grade.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector ParseKVector(string inputText, int grade)
        {
            var composer = CreateKVectorComposer(grade);
            
            foreach (var (id, scalar) in inputText.ParseXGaTerms())
                composer.AddTerm(id, scalar);

            return composer.GetKVector();
        }

        /// <summary>
        /// Computes the parse.
        /// </summary>
        /// <param name="inputText">The input text.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Parse(string inputText)
        {
            var composer = CreateMultivectorComposer();

            foreach (var (id, scalar) in inputText.ParseXGaTerms())
                composer.AddTerm(id, scalar);

            return composer.GetMultivector();
        }
        

        /// <summary>
        /// Creates a scalar.
        /// </summary>
        /// <param name="scalarValue">The scalar value.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar Scalar(double scalarValue)
        {
            if (!scalarValue.IsValid())
                throw new InvalidOperationException();

            return scalarValue.IsZero()
                ? ScalarZero
                : new XGaFloat64Scalar(this, scalarValue);
        }

        /// <summary>
        /// Computes the scalar from sum.
        /// </summary>
        /// <param name="scalar1">The first scalar.</param>
        /// <param name="scalar2">The second scalar.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ScalarFromSum(double scalar1, double scalar2)
        {
            return new XGaFloat64Scalar(
                this,

                scalar1 + scalar2
            );
        }

        /// <summary>
        /// Computes the scalar from sum.
        /// </summary>
        /// <param name="scalarValueList">The scalar value list.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ScalarFromSum(params double[] scalarValueList)
        {
            var scalar = 0d;

            foreach (var scalarValue in scalarValueList)
            {
                Debug.Assert(scalarValue.IsValid());

                if (scalarValue.IsZero())
                    continue;

                scalar += scalarValue;
            }

            return new XGaFloat64Scalar(this, scalar);
        }

        /// <summary>
        /// Computes the scalar from sum.
        /// </summary>
        /// <param name="scalarValueList">The scalar value list.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ScalarFromSum(IEnumerable<double> scalarValueList)
        {
            var scalar = 0d;

            foreach (var scalarValue in scalarValueList)
            {
                Debug.Assert(scalarValue.IsValid());

                if (scalarValue.IsZero())
                    continue;

                scalar += scalarValue;
            }

            return new XGaFloat64Scalar(this, scalar);
        }

        /// <summary>
        /// Computes the scalar from product.
        /// </summary>
        /// <param name="scalar1">The first scalar.</param>
        /// <param name="scalar2">The second scalar.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ScalarFromProduct(double scalar1, double scalar2)
        {
            return new XGaFloat64Scalar(
                this,
                scalar1 * scalar2
            );
        }

        /// <summary>
        /// Computes the scalar from product.
        /// </summary>
        /// <param name="sign">The sign (+1, -1 or 0).</param>
        /// <param name="scalar1">The first scalar.</param>
        /// <param name="scalar2">The second scalar.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ScalarFromProduct(int sign, double scalar1, double scalar2)
        {
            return new XGaFloat64Scalar(
                this,
                sign * scalar1 * scalar2
            );
        }

        /// <summary>
        /// Computes the scalar from product.
        /// </summary>
        /// <param name="scalarValueList">The scalar value list.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ScalarFromProduct(params double[] scalarValueList)
        {
            var scalar = 1d;

            foreach (var scalarValue in scalarValueList)
            {
                Debug.Assert(scalarValue.IsValid());

                if (scalarValue.IsZero())
                    return new XGaFloat64Scalar(this);

                scalar *= scalarValue;
            }

            return new XGaFloat64Scalar(this, scalar);
        }

        /// <summary>
        /// Computes the scalar from product.
        /// </summary>
        /// <param name="scalarValueList">The scalar value list.</param>
        /// <returns>The resulting scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ScalarFromProduct(IEnumerable<double> scalarValueList)
        {
            var scalar = 1d;

            foreach (var scalarValue in scalarValueList)
            {
                Debug.Assert(scalarValue.IsValid());

                if (scalarValue.IsZero())
                    return new XGaFloat64Scalar(this);

                scalar *= scalarValue;
            }

            return new XGaFloat64Scalar(this, scalar);
        }


        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="index">The zero-based index of the basis vector.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(int index)
        {
            var basisScalarDictionary =
                new SingleItemDictionary<IndexSet, double>(
                    index.ToUnitIndexSet(),
                    1d
                );

            return new XGaFloat64Vector(this, basisScalarDictionary);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="index">The zero-based index of the basis vector.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(int index, double scalar)
        {
            if (scalar.IsZero())
                return new XGaFloat64Vector(this);

            var basisScalarDictionary =
                new SingleItemDictionary<IndexSet, double>(
                    index.ToUnitIndexSet(),
                    scalar
                );

            return new XGaFloat64Vector(this, basisScalarDictionary);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="indexScalarPair">The index scalar pair.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(KeyValuePair<int, double> indexScalarPair)
        {
            return VectorTerm(indexScalarPair.Key, indexScalarPair.Value);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="basisVector">The basis vector.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(ulong basisVector)
        {
            var basisScalarDictionary =
                new SingleItemDictionary<IndexSet, double>(basisVector.ToUInt64IndexSet(), 1d);

            return new XGaFloat64Vector(this, basisScalarDictionary);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="basisVector">The basis vector.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(ulong basisVector, double scalar)
        {
            if (scalar.IsZero())
                return new XGaFloat64Vector(this);

            var basisScalarDictionary =
                new SingleItemDictionary<IndexSet, double>(basisVector.ToUInt64IndexSet(), scalar);

            return new XGaFloat64Vector(this, basisScalarDictionary);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="basisVector">The basis vector.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(IndexSet basisVector)
        {
            var basisScalarDictionary =
                new SingleItemDictionary<IndexSet, double>(basisVector, 1d);

            return new XGaFloat64Vector(this, basisScalarDictionary);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="basisVector">The basis vector.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(IndexSet basisVector, double scalar)
        {
            if (scalar.IsZero())
                return new XGaFloat64Vector(this);

            var basisScalarDictionary =
                new SingleItemDictionary<IndexSet, double>(basisVector, scalar);

            return new XGaFloat64Vector(this, basisScalarDictionary);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="indexScalarPair">The index scalar pair.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(KeyValuePair<ulong, double> indexScalarPair)
        {
            return VectorTerm(indexScalarPair.Key, indexScalarPair.Value);
        }

        /// <summary>
        /// Creates a vector term.
        /// </summary>
        /// <param name="indexScalarPair">The index scalar pair.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorTerm(KeyValuePair<IndexSet, double> indexScalarPair)
        {
            return VectorTerm(indexScalarPair.Key, indexScalarPair.Value);
        }

        
        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="x">The x.</param>
        /// <param name="y">The y.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(double x, double y)
        {
            return new XGaFloat64Vector(
                this,
                new[]{x, y}.ToValidXGaVectorDictionary()
            );
        }
        
        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="x">The x.</param>
        /// <param name="y">The y.</param>
        /// <param name="z">The z.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(double x, double y, double z)
        {
            return new XGaFloat64Vector(
                this,
                new[]{x, y, z}.ToValidXGaVectorDictionary()
            );
        }
        
        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="x">The x.</param>
        /// <param name="y">The y.</param>
        /// <param name="z">The z.</param>
        /// <param name="w">The w.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(double x, double y, double z, double w)
        {
            return new XGaFloat64Vector(
                this,
                new[]{x, y, z, w}.ToValidXGaVectorDictionary()
            );
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="scalarArray">The coefficients, in basis vector order.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(params double[] scalarArray)
        {
            return new XGaFloat64Vector(
                this,
                scalarArray.ToValidXGaVectorDictionary()
            );
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(IEnumerable<double> scalarList)
        {
            return new XGaFloat64Vector(
                this, 
                scalarList.ToValidXGaVectorDictionary()
            );
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
        {
            if (basisScalarDictionary.Count == 0 && basisScalarDictionary is not EmptyDictionary<IndexSet, double>)
                return VectorZero;

            if (basisScalarDictionary.Count == 1 && basisScalarDictionary is not SingleItemDictionary<IndexSet, double>)
                return VectorTerm(basisScalarDictionary.First());

            return new XGaFloat64Vector(
                this, 
                basisScalarDictionary
            );
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(IReadOnlyDictionary<int, double> basisScalarDictionary)
        {
            return new XGaFloat64Vector(
                this, 
                basisScalarDictionary.ToValidXGaVectorDictionary()
            );
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="termsCount">The terms count.</param>
        /// <param name="indexToScalarFunc">The index to scalar func.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(int termsCount, Func<int, double> indexToScalarFunc)
        {
            var composer = CreateVectorComposer();

            for (var index = 0; index < termsCount; index++)
            {
                var scalar = indexToScalarFunc(index);

                composer.SetVectorTerm(index, scalar);
            }

            return composer.GetVector();
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(LinFloat64Vector vector)
        {
            var idScalarDictionary =
                vector.GetIndexScalarDictionary().ToDictionary(
                    p => p.Key.ToUnitIndexSet(),
                    p => p.Value
                );

            return Vector(idScalarDictionary);
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(ILinFloat64Vector2D vector)
        {
            return CreateVectorComposer()
                .SetVectorTerm(0, vector.X)
                .SetVectorTerm(1, vector.Y)
                .GetVector();
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(ILinFloat64Vector3D vector)
        {
            return CreateVectorComposer()
                .SetVectorTerm(0, vector.X)
                .SetVectorTerm(1, vector.Y)
                .SetVectorTerm(2, vector.Z)
                .GetVector();
        }

        /// <summary>
        /// Creates a vector.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector Vector(ILinFloat64Vector4D vector)
        {
            return CreateVectorComposer()
                .SetVectorTerm(0, vector.X)
                .SetVectorTerm(1, vector.Y)
                .SetVectorTerm(2, vector.Z)
                .SetVectorTerm(3, vector.W)
                .GetVector();
        }


        /// <summary>
        /// Computes the vector symmetric.
        /// </summary>
        /// <param name="count">The number of items.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorSymmetric(int count)
        {
            return VectorSymmetric(count, 1d);
        }

        /// <summary>
        /// Computes the vector symmetric.
        /// </summary>
        /// <param name="count">The number of items.</param>
        /// <param name="scalarValue">The scalar value.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorSymmetric(int count, double scalarValue)
        {
            return count switch
            {
                < 0 => throw new InvalidOperationException(),

                0 => new XGaFloat64Vector(
                    this,
                    new EmptyDictionary<IndexSet, double>()
                ),

                1 => new XGaFloat64Vector(
                    this,
                    new SingleItemDictionary<IndexSet, double>(0.ToUnitIndexSet(), scalarValue)
                ),

                _ => new XGaFloat64Vector(
                    this,
                    new XGaFloat64RepeatedScalarVectorDictionary(count, scalarValue)
                )
            };
        }

        /// <summary>
        /// Computes the vector symmetric unit.
        /// </summary>
        /// <param name="count">The number of items.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector VectorSymmetricUnit(int count)
        {
            return VectorSymmetric(
                count,
                1d / Math.Sqrt(count)
            );
        }


        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="index1">The zero-based index of the first basis vector.</param>
        /// <param name="index2">The zero-based index of the second basis vector.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(int index1, int index2)
        {
            if (index1 < 0 || index2 < 0 || index1 == index2)
                throw new InvalidOperationException();

            // The outer product of basis vectors is anti-symmetric
            if (index1 > index2)
                return BivectorTerm(index2, index1, -1d);

            return new XGaFloat64Bivector(
                this,
                new SingleItemDictionary<IndexSet, double>(
                    IndexSet.Pair(index1, index2),
                    1d
                )
            );
        }

        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="index1">The zero-based index of the first basis vector.</param>
        /// <param name="index2">The zero-based index of the second basis vector.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(int index1, int index2, double scalar)
        {
            if (index1 < 0 || index2 < 0 || index1 == index2)
                throw new InvalidOperationException();

            // The outer product of basis vectors is anti-symmetric
            if (index1 > index2)
                return BivectorTerm(index2, index1, -scalar);

            if (scalar.IsZero())
                return new XGaFloat64Bivector(this);

            return new XGaFloat64Bivector(
                this,
                new SingleItemDictionary<IndexSet, double>(
                    IndexSet.Pair(index1, index2),
                    scalar
                )
            );
        }

        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="indexPair">The index pair.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(IPair<int> indexPair)
        {
            return new XGaFloat64Bivector(
                this,
                new SingleItemDictionary<IndexSet, double>(
                    indexPair.ToPairIndexSet(),
                    1d
                )
            );
        }

        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="indexPair">The index pair.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(IPair<int> indexPair, double scalar)
        {
            if (scalar.IsZero())
                return new XGaFloat64Bivector(this);

            return new XGaFloat64Bivector(
                this,
                new SingleItemDictionary<IndexSet, double>(
                    indexPair.ToPairIndexSet(),
                    scalar
                )
            );
        }

        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="indexScalarPair">The index scalar pair.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(KeyValuePair<Int32Pair, double> indexScalarPair)
        {
            return BivectorTerm(
                indexScalarPair.Key, indexScalarPair.Value);
        }

        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="indexScalarPair">The index scalar pair.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(KeyValuePair<IndexSet, double> indexScalarPair)
        {
            return BivectorTerm(indexScalarPair.Key, indexScalarPair.Value);
        }

        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(IndexSet basisBlade)
        {
            return new XGaFloat64Bivector(
                this,
                new SingleItemDictionary<IndexSet, double>(basisBlade, 1d)
            );
        }

        /// <summary>
        /// Creates a bivector term.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector BivectorTerm(IndexSet basisBlade, double scalar)
        {
            if (scalar.IsZero())
                return new XGaFloat64Bivector(this);

            return new XGaFloat64Bivector(
                this,
                new SingleItemDictionary<IndexSet, double>(basisBlade, scalar)
            );
        }

        
        /// <summary>
        /// Creates a bivector.
        /// </summary>
        /// <param name="scalarArray">The coefficients, in basis vector order.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector(params double[] scalarArray)
        {
            return new XGaFloat64Bivector(
                this,
                scalarArray.ToValidXGaBivectorDictionary()
            );
        }

        /// <summary>
        /// Creates a bivector.
        /// </summary>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector(IEnumerable<double> scalarList)
        {
            return new XGaFloat64Bivector(
                this, 
                scalarList.ToValidXGaBivectorDictionary()
            );
        }
        
        /// <summary>
        /// Creates a bivector.
        /// </summary>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector(IReadOnlyDictionary<IndexPair, double> basisScalarDictionary)
        {
            return new XGaFloat64Bivector(
                this,
                basisScalarDictionary.CreateBivectorDictionary()
            );
        }

        /// <summary>
        /// Creates a bivector.
        /// </summary>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector(IReadOnlyDictionary<Int32Pair, double> basisScalarDictionary)
        {
            return new XGaFloat64Bivector(
                this,
                basisScalarDictionary.CreateBivectorDictionary()
            );
        }

        /// <summary>
        /// Creates a bivector.
        /// </summary>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector(IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
        {
            if (basisScalarDictionary.Count == 0 && basisScalarDictionary is not EmptyDictionary<IndexSet, double>)
                return BivectorZero;

            if (basisScalarDictionary.Count == 1 && basisScalarDictionary is not SingleItemDictionary<IndexSet, double>)
                return BivectorTerm(basisScalarDictionary.First());

            return new XGaFloat64Bivector(
                this,
                basisScalarDictionary
            );
        }


        /// <summary>
        /// Computes the bivector 2D.
        /// </summary>
        /// <param name="scalar01">The scalar 01.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector2D(double scalar01)
        {
            return CreateBivectorComposer()
                .SetBivectorTerm(0, 1, scalar01)
                .GetBivector();
        }

        /// <summary>
        /// Computes the bivector 3D.
        /// </summary>
        /// <param name="scalar01">The scalar 01.</param>
        /// <param name="scalar02">The scalar 02.</param>
        /// <param name="scalar12">The scalar 12.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector3D(double scalar01, double scalar02, double scalar12)
        {
            return CreateBivectorComposer()
                .SetBivectorTerm(0, 1, scalar01)
                .SetBivectorTerm(0, 2, scalar02)
                .SetBivectorTerm(1, 2, scalar12)
                .GetBivector();
        }

        /// <summary>
        /// Computes the bivector 3D.
        /// </summary>
        /// <param name="bivector">The bivector.</param>
        /// <returns>The resulting bivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Bivector Bivector3D(LinFloat64Bivector3D bivector)
        {
            return CreateBivectorComposer()
                .SetBivectorTerm(0, 1, bivector.Xy)
                .SetBivectorTerm(0, 2, bivector.Xz)
                .SetBivectorTerm(1, 2, bivector.Yz)
                .GetBivector();
        }


        /// <summary>
        /// Computes the trivector term.
        /// </summary>
        /// <param name="index1">The zero-based index of the first basis vector.</param>
        /// <param name="index2">The zero-based index of the second basis vector.</param>
        /// <param name="index3">The zero-based index of the third basis vector.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector TrivectorTerm(int index1, int index2, int index3)
        {
            if (index1 < 0 || index2 <= index1 || index3 <= index2)
                throw new InvalidOperationException();

            return new XGaFloat64HigherKVector(
                this,
                3,
                new SingleItemDictionary<IndexSet, double>(
                    IndexSet.Triplet(index1, index2, index3),
                    1d
                )
            );
        }

        /// <summary>
        /// Computes the trivector term.
        /// </summary>
        /// <param name="index1">The zero-based index of the first basis vector.</param>
        /// <param name="index2">The zero-based index of the second basis vector.</param>
        /// <param name="index3">The zero-based index of the third basis vector.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector TrivectorTerm(int index1, int index2, int index3, double scalar)
        {
            if (index1 < 0 || index2 <= index1 || index3 <= index2)
                throw new InvalidOperationException();

            if (scalar.IsZero())
                return new XGaFloat64HigherKVector(this, 3);
            
            return new XGaFloat64HigherKVector(
                this,
                3,
                new SingleItemDictionary<IndexSet, double>(
                    IndexSet.Triplet(index1, index2, index3),
                    scalar
                )
            );
        }

        
        /// <summary>
        /// Computes the higher k-vector zero.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector HigherKVectorZero(int grade)
        {
            return new XGaFloat64HigherKVector(this, grade);
        }


        /// <summary>
        /// Computes the higher k-vector term.
        /// </summary>
        /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector HigherKVectorTerm(IndexSet id)
        {
            var grade = id.Count;

            return new XGaFloat64HigherKVector(
                this,
                grade,
                new SingleItemDictionary<IndexSet, double>(id, 1d)
            );
        }

        /// <summary>
        /// Computes the higher k-vector term.
        /// </summary>
        /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector HigherKVectorTerm(IndexSet id, double scalar)
        {
            var grade = id.Count;

            return scalar.IsZero()
                ? new XGaFloat64HigherKVector(this, grade)
                : new XGaFloat64HigherKVector(this, grade, new SingleItemDictionary<IndexSet, double>(id, scalar));
        }

        /// <summary>
        /// Computes the higher k-vector term.
        /// </summary>
        /// <param name="term">The (basis blade id, scalar) term.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector HigherKVectorTerm(KeyValuePair<IndexSet, double> term)
        {
            var (id, scalar) = term.ToTuple();

            var grade = id.Count;

            return scalar.IsZero()
                ? new XGaFloat64HigherKVector(this, grade)
                : new XGaFloat64HigherKVector(this, grade, new SingleItemDictionary<IndexSet, double>(id, scalar));
        }

        
        /// <summary>
        /// Computes the higher k-vector.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <param name="scalarArray">The coefficients, in basis vector order.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector HigherKVector(int grade, params double[] scalarArray)
        {
            return grade >= 3
                ? new XGaFloat64HigherKVector(this, grade, scalarArray.ToValidXGaKVectorDictionary(grade))
                : throw new InvalidOperationException();
        }

        /// <summary>
        /// Computes the higher k-vector.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector HigherKVector(int grade, IEnumerable<double> scalarList)
        {
            return grade >= 3
                ? new XGaFloat64HigherKVector(this, grade, scalarList.ToValidXGaKVectorDictionary(grade))
                : throw new InvalidOperationException();
        }

        /// <summary>
        /// Computes the higher k-vector.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting higher k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64HigherKVector HigherKVector(int grade, IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
        {
            if (basisScalarDictionary.Count == 0 && basisScalarDictionary is not EmptyDictionary<IndexSet, double>)
                return HigherKVectorZero(grade);

            if (basisScalarDictionary.Count == 1 && basisScalarDictionary is not SingleItemDictionary<IndexSet, double>)
                return HigherKVectorTerm(basisScalarDictionary.First());

            return new XGaFloat64HigherKVector(
                this,
                grade,
                basisScalarDictionary
            );
        }


        /// <summary>
        /// Computes the k-vector zero.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVectorZero(int grade)
        {
            if (grade < 0)
                throw new ArgumentOutOfRangeException(nameof(grade));

            return grade switch
            {
                0 => ScalarZero,
                1 => VectorZero,
                2 => BivectorZero,
                _ => new XGaFloat64HigherKVector(this, grade)
            };
        }


        /// <summary>
        /// Computes the k-vector term.
        /// </summary>
        /// <param name="term">The (basis blade id, scalar) term.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVectorTerm(KeyValuePair<IndexSet, double> term)
        {
            var grade = term.Key.Count;

            return grade switch
            {
                0 => new XGaFloat64Scalar(this, term.Value),
                1 => new XGaFloat64Vector(this, term),
                2 => new XGaFloat64Bivector(this, term),
                _ => new XGaFloat64HigherKVector(this, term)
            };
        }

        /// <summary>
        /// Computes the k-vector term.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVectorTerm(IndexSet basisBlade)
        {
            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(basisBlade, 1d)
            );
        }

        /// <summary>
        /// Computes the k-vector term.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVectorTerm(IndexSet basisBlade, double scalar)
        {
            var grade = basisBlade.Count;

            if (scalar.IsZero())
                return KVectorZero(grade);

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(basisBlade, scalar)
            );
        }

        /// <summary>
        /// Computes the k-vector term.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVectorTerm(ulong basisBlade)
        {
            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(basisBlade.ToUInt64IndexSet(), 1d)
            );
        }

        /// <summary>
        /// Computes the k-vector term.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVectorTerm(ulong basisBlade, double scalar)
        {
            var grade = basisBlade.Grade();

            if (scalar.IsZero())
                return KVectorZero(grade);

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(basisBlade.ToUInt64IndexSet(), scalar)
            );
        }

        
        /// <summary>
        /// Computes the k-vector.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <param name="scalarArray">The coefficients, in basis vector order.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVector(int grade, params double[] scalarArray)
        {
            return grade switch
            {
                < 0 => throw new InvalidOperationException(),
                0 => scalarArray.Length switch
                {
                    0 => ScalarZero,
                    1 => Scalar(scalarArray[0]),
                    _ => throw new InvalidOperationException()
                },
                1 => Vector(scalarArray),
                2 => Bivector(scalarArray),
                _ => new XGaFloat64HigherKVector(this, grade, scalarArray.ToValidXGaKVectorDictionary(grade))
            };
        }

        /// <summary>
        /// Computes the k-vector.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVector(int grade, IEnumerable<double> scalarList)
        {
            return grade switch
            {
                < 0 => throw new InvalidOperationException(),
                0 => scalarList.Count() switch
                {
                    0 => ScalarZero,
                    1 => Scalar(scalarList.First()),
                    _ => throw new InvalidOperationException()
                },
                1 => Vector(scalarList),
                2 => Bivector(scalarList),
                _ => new XGaFloat64HigherKVector(this, grade, scalarList.ToValidXGaKVectorDictionary(grade))
            };
        }

        /// <summary>
        /// Computes the k-vector.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector KVector(int grade, IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
        {
            if (basisScalarDictionary.Count == 0 && basisScalarDictionary is not EmptyDictionary<IndexSet, double>)
                return KVectorZero(grade);

            if (basisScalarDictionary.Count == 1 && basisScalarDictionary is not SingleItemDictionary<IndexSet, double>)
                return KVectorTerm(basisScalarDictionary.First());

            return grade switch
            {
                0 => new XGaFloat64Scalar(this, basisScalarDictionary),
                1 => new XGaFloat64Vector(this, basisScalarDictionary),
                2 => new XGaFloat64Bivector(this, basisScalarDictionary),
                _ => new XGaFloat64HigherKVector(this, grade, basisScalarDictionary)
            };
        }


        /// <summary>
        /// Computes the pseudo-scalar.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector PseudoScalar(int vSpaceDimensions)
        {
            var id = GetBasisPseudoScalarId(vSpaceDimensions);

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(id, 1d)
            );
        }

        /// <summary>
        /// Computes the pseudo-scalar.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="scalarValue">The scalar value.</param>
        /// <returns>The resulting k-vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector PseudoScalar(int vSpaceDimensions, double scalarValue)
        {
            var id = GetBasisPseudoScalarId(vSpaceDimensions);

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(id, scalarValue)
            );
        }

        /// <summary>
        /// Computes the pseudo-scalar reverse.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting k-vector.</returns>
        public XGaFloat64KVector PseudoScalarReverse(int vSpaceDimensions)
        {
            var id =
                GetBasisPseudoScalarId(vSpaceDimensions);

            var scalar =
                vSpaceDimensions.ReverseIsNegativeOfGrade()
                    ? -1d : 1d;

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(id, scalar)
            );
        }

        /// <summary>
        /// Computes the pseudo-scalar conjugate.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting k-vector.</returns>
        public XGaFloat64KVector PseudoScalarConjugate(int vSpaceDimensions)
        {
            var id =
                GetBasisPseudoScalarId(vSpaceDimensions);

            var sign =
                HermitianConjugateSign(id);

            if (sign.IsZero)
                throw new DivideByZeroException();

            var scalar = sign.ToFloat64();

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(id, scalar)
            );
        }

        /// <summary>
        /// Computes the pseudo-scalar e inverse.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting k-vector.</returns>
        public XGaFloat64KVector PseudoScalarEInverse(int vSpaceDimensions)
        {
            var id =
                GetBasisPseudoScalarId(vSpaceDimensions);

            var sign =
                EGpSquaredSign(id);

            var scalar = sign.ToFloat64();

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(id, scalar)
            );
        }

        /// <summary>
        /// Computes the pseudo-scalar inverse.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting k-vector.</returns>
        public XGaFloat64KVector PseudoScalarInverse(int vSpaceDimensions)
        {
            var id =
                GetBasisPseudoScalarId(vSpaceDimensions);

            var sign =
                GpSquaredSign(id);

            if (sign.IsZero)
                throw new DivideByZeroException();

            var scalar = sign.ToFloat64();

            return KVectorTerm(
                new KeyValuePair<IndexSet, double>(id, scalar)
            );
        }

        
        /// <summary>
        /// Computes the outer (wedge) product of this element with <paramref name="mvList"/> (this is the left operand).
        /// </summary>
        /// <param name="mvList">The multivector list.</param>
        /// <returns>The outer (wedge) product.</returns>
        public XGaFloat64KVector Op(IEnumerable<XGaFloat64Vector> mvList)
        {
            XGaFloat64KVector blade = ScalarOne;

            foreach (var vector in mvList)
            {
                var newBlade = blade.Op(vector);

                if (newBlade.IsZero)
                    return ScalarZero;

                blade = newBlade;
            }

            return blade;
        }

        /// <summary>
        /// Computes the scalar product (an to blade).
        /// </summary>
        /// <param name="mvList">The multivector list.</param>
        /// <returns>The resulting k-vector.</returns>
        public XGaFloat64KVector SpanToBlade(IEnumerable<XGaFloat64Vector> mvList)
        {
            XGaFloat64KVector blade = ScalarOne;

            foreach (var vector in mvList)
            {
                var vectorNorm = vector.EMagnitude();

                if (vectorNorm.IsNearZero()) continue;

                var newBlade = blade.Op(vector);

                // Dependent vectors are found relative to the magnitudes of the operands
                if (newBlade.EMagnitude() <= Float64Utils.DefaultTolerance * vectorNorm * blade.EMagnitude())
                    continue;

                blade = newBlade;
            }

            return blade;
        }

        
        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(IndexSet id)
        {
            var grade = id.Count;

            var gradeKVectorDictionary = new SingleItemDictionary<int, XGaFloat64KVector>(
                grade,
                KVectorTerm(id, 1d)
            );

            return new XGaFloat64GradedMultivector(
                this,
                gradeKVectorDictionary
            );
        }

        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(IndexSet id, double scalar)
        {
            var grade = id.Count;

            if (scalar.IsZero())
                return GradedMultivectorZero;

            var gradeKVectorDictionary = new SingleItemDictionary<int, XGaFloat64KVector>(
                grade,
                KVectorTerm(id, scalar)
            );

            return new XGaFloat64GradedMultivector(
                this,

                gradeKVectorDictionary
            );
        }

        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="basisScalarPair">The basis scalar pair.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(KeyValuePair<IndexSet, double> basisScalarPair)
        {
            var (id, scalar) = basisScalarPair.ToTuple();
            var grade = id.Count;

            if (scalar.IsZero())
                return GradedMultivectorZero;

            var gradeKVectorDictionary = new SingleItemDictionary<int, XGaFloat64KVector>(
                grade,
                KVectorTerm(basisScalarPair)
            );

            return new XGaFloat64GradedMultivector(
                this,

                gradeKVectorDictionary
            );
        }

        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="scalarArray">The coefficients, in basis vector order.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(params double[] scalarArray)
        {
            var kVectorGroups =
                scalarArray
                    .ToValidXGaUniformMultivectorDictionary()
                    .GroupBy(p => p.Key.Count);

            var composer = CreateMultivectorComposer();

            foreach (var group in kVectorGroups)
                composer.AddKVectorTerms(group.Key, group);
            
            return composer.GetGradedMultivector();
        }

        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(IReadOnlyList<double> scalarList)
        {
            var kVectorGroups =
                scalarList
                    .ToValidXGaUniformMultivectorDictionary()
                    .GroupBy(p => p.Key.Count);

            var composer = CreateMultivectorComposer();

            foreach (var group in kVectorGroups)
                composer.AddKVectorTerms(group.Key, group);
            
            return composer.GetGradedMultivector();
        }

        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="termList">The term list.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(IReadOnlyDictionary<IndexSet, double> termList)
        {
            return CreateMultivectorComposer()
                .SetTerms(termList)
                .GetGradedMultivector();
        }

        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="gradeKVectorDictionary">The grade k-vector dictionary.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(IReadOnlyDictionary<int, XGaFloat64KVector> gradeKVectorDictionary)
        {
            if (gradeKVectorDictionary.Count == 0 && gradeKVectorDictionary is not EmptyDictionary<int, XGaFloat64KVector>)
                return GradedMultivectorZero;

            if (gradeKVectorDictionary.Count == 1 && gradeKVectorDictionary is not SingleItemDictionary<int, XGaFloat64KVector>)
                return gradeKVectorDictionary.Values.First().ToGradedMultivector();

            return new XGaFloat64GradedMultivector(this, gradeKVectorDictionary);
        }

        /// <summary>
        /// Creates a graded multivector.
        /// </summary>
        /// <param name="termList">The term list.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivector(IEnumerable<KeyValuePair<IndexSet, double>> termList)
        {
            return CreateMultivectorComposer()
                .AddTerms(termList)
                .GetGradedMultivector();
        }
        
        /// <summary>
        /// Computes the graded multivector from sum.
        /// </summary>
        /// <param name="kVectorList">The k-vector list.</param>
        /// <returns>The resulting graded multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivector GradedMultivectorFromSum(IEnumerable<XGaFloat64KVector> kVectorList)
        {
            var gradeKVectorDictionary =
                SumToGradeKVectorDictionary(kVectorList);

            return gradeKVectorDictionary.Count switch
            {
                0 => GradedMultivectorZero,

                1 => new XGaFloat64GradedMultivector(
                    this,
                    new SingleItemDictionary<int, XGaFloat64KVector>(
                        gradeKVectorDictionary.First()
                    )
                ),

                _ => new XGaFloat64GradedMultivector(
                    this,
                    gradeKVectorDictionary
                )
            };
        }

        
        /// <summary>
        /// Creates a uniform multivector.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <returns>The resulting uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector UniformMultivector(IndexSet basisBlade)
        {
            return new XGaFloat64UniformMultivector(this,

                new SingleItemDictionary<IndexSet, double>(
                    basisBlade,
                    1d
                ));
        }

        /// <summary>
        /// Creates a uniform multivector.
        /// </summary>
        /// <param name="basisBlade">The basis blade.</param>
        /// <param name="scalar">The scalar value.</param>
        /// <returns>The resulting uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector UniformMultivector(IndexSet basisBlade, double scalar)
        {
            if (scalar.IsZero())
                return new XGaFloat64UniformMultivector(this);

            return new XGaFloat64UniformMultivector(this,

                new SingleItemDictionary<IndexSet, double>(
                    basisBlade,
                    scalar
                ));
        }

        /// <summary>
        /// Creates a uniform multivector.
        /// </summary>
        /// <param name="basisScalarPair">The basis scalar pair.</param>
        /// <returns>The resulting uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector UniformMultivector(KeyValuePair<IndexSet, double> basisScalarPair)
        {
            return UniformMultivector(

                basisScalarPair.Key,
                basisScalarPair.Value
            );
        }

        /// <summary>
        /// Creates a uniform multivector.
        /// </summary>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector UniformMultivector(params double[] scalarList)
        {
            return new XGaFloat64UniformMultivector(
                this, 
                scalarList.ToValidXGaUniformMultivectorDictionary()
            );
        }

        /// <summary>
        /// Creates a uniform multivector.
        /// </summary>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector UniformMultivector(IReadOnlyList<double> scalarList)
        {
            return new XGaFloat64UniformMultivector(
                this, 
                scalarList.ToValidXGaUniformMultivectorDictionary()
            );
        }

        /// <summary>
        /// Creates a uniform multivector.
        /// </summary>
        /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
        /// <returns>The resulting uniform multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivector UniformMultivector(IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
        {
            if (basisScalarDictionary.Count == 0 && basisScalarDictionary is not EmptyDictionary<IndexSet, double>)
                return UniformMultivectorZero;

            if (basisScalarDictionary.Count == 1 && basisScalarDictionary is not SingleItemDictionary<IndexSet, double>)
                return UniformMultivector(basisScalarDictionary.First());

            return new XGaFloat64UniformMultivector(
                this,
                basisScalarDictionary
            );
        }

        
        /// <summary>
        /// Creates a multivector.
        /// </summary>
        /// <param name="scalarArray">The coefficients, in basis vector order.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Multivector(params double[] scalarArray)
        {
            var kVectorGroups =
                scalarArray
                    .ToValidXGaUniformMultivectorDictionary()
                    .GroupBy(p => p.Key.Count);

            var composer = CreateMultivectorComposer();

            foreach (var group in kVectorGroups)
                composer.AddKVectorTerms(group.Key, group);
            
            return composer.GetMultivector();
        }
        
        /// <summary>
        /// Creates a multivector.
        /// </summary>
        /// <param name="scalarList">The scalar list.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Multivector(IReadOnlyList<double> scalarList)
        {
            var kVectorGroups =
                scalarList
                    .ToValidXGaUniformMultivectorDictionary()
                    .GroupBy(p => p.Key.Count);

            var composer = CreateMultivectorComposer();

            foreach (var group in kVectorGroups)
                composer.AddKVectorTerms(group.Key, group);
            
            return composer.GetMultivector();
        }

        /// <summary>
        /// Creates a multivector.
        /// </summary>
        /// <param name="termList">The term list.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Multivector(IReadOnlyDictionary<IndexSet, double> termList)
        {
            return CreateMultivectorComposer()
                .SetTerms(termList)
                .GetMultivector();
        }

        /// <summary>
        /// Creates a multivector.
        /// </summary>
        /// <param name="gradeKVectorDictionary">The grade k-vector dictionary.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Multivector(IReadOnlyDictionary<int, XGaFloat64KVector> gradeKVectorDictionary)
        {
            if (gradeKVectorDictionary.Count == 0 && gradeKVectorDictionary is not EmptyDictionary<int, XGaFloat64KVector>)
                return ScalarZero;

            if (gradeKVectorDictionary.Count == 1 && gradeKVectorDictionary is not SingleItemDictionary<int, XGaFloat64KVector>)
                return gradeKVectorDictionary.Values.First();

            return new XGaFloat64GradedMultivector(this, gradeKVectorDictionary);
        }

        /// <summary>
        /// Creates a multivector.
        /// </summary>
        /// <param name="termList">The term list.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Multivector(IEnumerable<KeyValuePair<IndexSet, double>> termList)
        {
            return CreateMultivectorComposer()
                .AddTerms(termList)
                .GetMultivector();
        }
        
        /// <summary>
        /// Computes the multivector from sum.
        /// </summary>
        /// <param name="kVectorList">The k-vector list.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector MultivectorFromSum(IEnumerable<XGaFloat64KVector> kVectorList)
        {
            var gradeKVectorDictionary =
                SumToGradeKVectorDictionary(kVectorList);

            return gradeKVectorDictionary.Count switch
            {
                0 => ScalarZero,
                1 => gradeKVectorDictionary.Values.First(),
                _ => new XGaFloat64GradedMultivector(
                    this,
                    gradeKVectorDictionary
                )
            };
        }
        
        /// <summary>
        /// Computes the multivector 2D.
        /// </summary>
        /// <param name="scalar">The scalar value.</param>
        /// <param name="vectorScalar0">The 0th vector scalar.</param>
        /// <param name="vectorScalar1">The first vector scalar.</param>
        /// <param name="bivectorScalar">The bivector scalar.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Multivector2D(double scalar, double vectorScalar0, double vectorScalar1, double bivectorScalar)
        {
            return CreateMultivectorComposer()
                .SetScalarTerm(scalar)
                .SetVectorTerm(0, vectorScalar0)
                .SetVectorTerm(1, vectorScalar1)
                .SetBivectorTerm(0, 1, bivectorScalar)
                .GetMultivector();
        }


        /// <summary>
        /// Sums to grade k-vector dictionary.
        /// </summary>
        /// <param name="kVectorList">The k-vector list.</param>
        /// <returns>The resulting dictionary.</returns>
        protected Dictionary<int, XGaFloat64KVector> SumToGradeKVectorDictionary(IEnumerable<XGaFloat64KVector> kVectorList)
        {
            var gradeKVectorDictionary = new Dictionary<int, XGaFloat64KVector>();

            foreach (var kVector in kVectorList)
            {
                if (kVector.IsZero) continue;

                var grade = kVector.Grade;

                if (gradeKVectorDictionary.TryGetValue(grade, out var kv1))
                {
                    var kv2 = kv1.AddSameGrade(kVector);

                    if (kv2.IsZero)
                        gradeKVectorDictionary.Remove(grade);
                    else
                        gradeKVectorDictionary[grade] = kv2;

                    continue;
                }

                gradeKVectorDictionary.Add(grade, kVector);
            }

            return gradeKVectorDictionary;
        }
        
        
        /// <summary>
        /// Convert matrix to bivector without validation (used internally after Householder transformations)
        /// </summary>
        /// <param name="matrix">Input matrix</param>
        /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
        /// <returns>Corresponding bivector</returns>
        public XGaFloat64Bivector MatrixToBivector(Matrix<double> matrix, double tolerance = Float64Utils.DefaultTolerance)
        {
            var n = matrix.RowCount;
            var composer = CreateBivectorComposer();
            
            for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
            {
                var value = (matrix[i, j] - matrix[j, i]) / 2;
                if (!value.IsNearZero(tolerance)) 
                    composer.AddBivectorTerm(i, j, value);
            }
            
            return composer.GetBivector();
        }
    }
}

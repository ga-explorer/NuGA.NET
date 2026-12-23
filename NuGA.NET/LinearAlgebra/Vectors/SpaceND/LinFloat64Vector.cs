using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Storage;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.SpaceND;

/// <summary>
/// An immutable vector of arbitrary dimension over <see cref="double"/>, stored densely as a
/// Math.NET Numerics <see cref="Vector{T}"/> of <see cref="double"/> scalars.
/// </summary>
/// <remarks>
/// Storage invariants (checked by <see cref="IsValid"/>): no NaN components, no trailing zero
/// components, and <see cref="VSpaceDimensions"/> equal to the storage length. The storage
/// length is one more than the largest non-zero index, so a vector does not carry the dimension
/// of the space it lives in; missing indices are zero components and all operations treat them
/// as such. <see cref="Count"/> is the number of non-zero components, exactly the number of
/// terms the sparse term-dictionary representation of this vector would store. Every operation
/// returns a new vector and the internal storage is never exposed or mutated. Build vectors
/// term by term with <see cref="LinFloat64VectorComposer"/>, which hands its terms over to this
/// class. Pointwise operations skip zero components, so a zero component can never turn into
/// NaN by combining zero with infinity or NaN, matching the sparse semantics of this class.
/// </remarks>
public sealed class LinFloat64Vector :
    IReadOnlyDictionary<int, double>,
    ILinFloat64Vector
{
    /// <summary>
    /// The shared zero-length dense storage used by all zero vectors. It is never mutated,
    /// since all operations on zero vectors return existing vectors.
    /// </summary>
    private static readonly Vector<double> EmptyStorage =
        Vector<double>.Build.Dense(0);


    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Vector Zero { get; }
        = new LinFloat64Vector();


    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="basisScalarPair">The basis scalar pair.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(KeyValuePair<int, double> basisScalarPair)
    {
        return new LinFloat64Vector(basisScalarPair);
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="item0">The item 0.</param>
    /// <param name="item1">The first item.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(double item0, double item1)
    {
        return new LinFloat64Vector(
            ToValidScalarArray(new[] { item0, item1 })
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(params double[] scalarList)
    {
        return new LinFloat64Vector(
            ToValidScalarArray((double[])scalarList.Clone())
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IReadOnlyList<double> scalarList)
    {
        var scalarArray = new double[scalarList.Count];

        for (var i = 0; i < scalarArray.Length; i++)
            scalarArray[i] = scalarList[i];

        return new LinFloat64Vector(ToValidScalarArray(scalarArray));
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IEnumerable<double> scalarList)
    {
        return new LinFloat64Vector(
            ToValidScalarArray(scalarList.ToArray())
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="basisScalarPair">The basis scalar pair.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static LinFloat64Vector Create(IReadOnlyDictionary<int, double> basisScalarPair)
    {
        return new LinFloat64Vector(basisScalarPair.ToSimpleDictionary());
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IPair<double> tuple)
    {
        return new LinFloat64Vector(
            ToValidScalarArray(tuple.GetItemArray())
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(ITriplet<double> tuple)
    {
        return new LinFloat64Vector(
            ToValidScalarArray(tuple.GetItemArray())
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IQuad<double> tuple)
    {
        return new LinFloat64Vector(
            ToValidScalarArray(tuple.GetItemArray())
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IQuint<double> tuple)
    {
        return new LinFloat64Vector(
            ToValidScalarArray(tuple.GetItemArray())
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IQuint<Float64Scalar> tuple)
    {
        return new LinFloat64Vector(
            tuple.GetItemArray().CreateValidLinVectorDictionary()
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IHexad<double> tuple)
    {
        return new LinFloat64Vector(
            ToValidScalarArray(tuple.GetItemArray())
        );
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Create(IHexad<Float64Scalar> tuple)
    {
        return new LinFloat64Vector(
            tuple.GetItemArray().CreateValidLinVectorDictionary()
        );
    }


    /// <summary>
    /// Creates a vector basis.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector CreateBasis(int index)
    {
        if (index < 0)
            throw new ArgumentOutOfRangeException(
                nameof(index),
                "Basis index must be non-negative"
            );

        var scalarArray = new double[index + 1];
        scalarArray[index] = 1d;

        return new LinFloat64Vector(scalarArray);
    }

    /// <summary>
    /// Creates a vector scaled basis.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector CreateScaledBasis(int index, double scalar)
    {
        if (scalar.IsZero())
            return Zero;

        if (index < 0)
            throw new ArgumentOutOfRangeException(
                nameof(index),
                "Basis index must be non-negative"
            );

        var scalarArray = new double[index + 1];
        scalarArray[index] = scalar;

        return new LinFloat64Vector(scalarArray);
    }


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator -(LinFloat64Vector mv1)
    {
        return mv1.Negative();
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator +(LinFloat64Vector mv1, LinFloat64Vector vector2)
    {
        return mv1.Add(vector2);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator -(LinFloat64Vector mv1, LinFloat64Vector vector2)
    {
        return mv1.Subtract(vector2);
    }


    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(LinFloat64Vector mv1, IntegerSign vector2)
    {
        if (vector2.IsZero || mv1.IsZero)
            return Zero;

        return vector2.IsPositive ? mv1 : mv1.Negative();
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(IntegerSign mv1, LinFloat64Vector vector2)
    {
        if (mv1.IsZero || vector2.IsZero)
            return Zero;

        return mv1.IsPositive ? vector2 : vector2.Negative();
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(LinFloat64Vector mv1, int vector2)
    {
        return mv1.Times(vector2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(int mv1, LinFloat64Vector vector2)
    {
        return vector2.Times(mv1);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(LinFloat64Vector mv1, uint vector2)
    {
        return mv1.Times(vector2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(uint mv1, LinFloat64Vector vector2)
    {
        return vector2.Times(mv1);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(LinFloat64Vector mv1, long vector2)
    {
        return mv1.Times(vector2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(long mv1, LinFloat64Vector vector2)
    {
        return vector2.Times(mv1);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(LinFloat64Vector mv1, ulong vector2)
    {
        return mv1.Times(vector2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(ulong mv1, LinFloat64Vector vector2)
    {
        return vector2.Times(mv1);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(LinFloat64Vector mv1, float vector2)
    {
        return mv1.Times(vector2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(float mv1, LinFloat64Vector vector2)
    {
        return vector2.Times(mv1);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(LinFloat64Vector mv1, double vector2)
    {
        return mv1.Times(vector2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator *(double mv1, LinFloat64Vector vector2)
    {
        return vector2.Times(mv1);
    }


    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator /(LinFloat64Vector mv1, IntegerSign vector2)
    {
        if (vector2.IsZero)
            throw new DivideByZeroException();

        return vector2.IsPositive ? mv1 : mv1.Negative();
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator /(LinFloat64Vector mv1, int vector2)
    {
        return mv1.Divide(vector2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator /(LinFloat64Vector mv1, uint vector2)
    {
        return mv1.Divide(vector2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator /(LinFloat64Vector mv1, long vector2)
    {
        return mv1.Divide(vector2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator /(LinFloat64Vector mv1, ulong vector2)
    {
        return mv1.Divide(vector2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator /(LinFloat64Vector mv1, float vector2)
    {
        return mv1.Divide(vector2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector operator /(LinFloat64Vector mv1, double vector2)
    {
        return mv1.Divide(vector2);
    }


    private readonly Vector<double> _vector;

    /// <summary>
    /// The number of non-zero components; this is the number of terms a sparse
    /// term-dictionary representation of this vector would store.
    /// </summary>
    private readonly int _nonZeroCount;


    /// <summary>
    /// The dimensions of the base vector space, dynamically determined from
    /// the largest non-zero term; this equals the length of the dense storage
    /// </summary>
    public int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the count of non-zero terms.
    /// </summary>
    public int Count
        => _nonZeroCount;

    /// <summary>
    /// Gets the first index.
    /// </summary>
    public int FirstIndex
    {
        get
        {
            if (IsZero)
                return -1;

            var scalarArray = ScalarArray;

            for (var i = 0; i < scalarArray.Length; i++)
                if (scalarArray[i] != 0d)
                    return i;

            return -1;
        }
    }

    /// <summary>
    /// Gets the last index.
    /// </summary>
    public int LastIndex
        => IsZero ? -1 : VSpaceDimensions - 1;

    /// <summary>
    /// Gets a value indicating whether this object is zero.
    /// </summary>
    public bool IsZero
        => _nonZeroCount == 0;

    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X
        => this[0];

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y
        => this[1];

    /// <summary>
    /// Gets the z component.
    /// </summary>
    public double Z
        => this[2];

    /// <summary>
    /// Gets the w component.
    /// </summary>
    public double W
        => this[3];

    /// <summary>
    /// Gets the indices.
    /// </summary>
    public IEnumerable<int> Indices
    {
        get
        {
            var scalarArray = ScalarArray;

            for (var i = 0; i < scalarArray.Length; i++)
                if (scalarArray[i] != 0d)
                    yield return i;
        }
    }

    /// <summary>
    /// Gets the scalars.
    /// </summary>
    public IEnumerable<double> Scalars
    {
        get
        {
            var scalarArray = ScalarArray;

            for (var i = 0; i < scalarArray.Length; i++)
                if (scalarArray[i] != 0d)
                    yield return scalarArray[i];
        }
    }

    /// <summary>
    /// Gets the index scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<int, double>> IndexScalarPairs
    {
        get
        {
            var scalarArray = ScalarArray;

            for (var i = 0; i < scalarArray.Length; i++)
                if (scalarArray[i] != 0d)
                    yield return new KeyValuePair<int, double>(i, scalarArray[i]);
        }
    }

    /// <summary>
    /// Gets the index scalar tuples.
    /// </summary>
    public IEnumerable<Tuple<int, double>> IndexScalarTuples
        => IndexScalarPairs.Select(
            p => new Tuple<int, double>(p.Key, p.Value)
        );

    /// <summary>
    /// Gets the basis scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<LinBasisVector, double>> BasisScalarPairs
    {
        get
        {
            return IndexScalarPairs.Select(p =>
                new KeyValuePair<LinBasisVector, double>(
                    p.Key.ToLinBasisVector(),
                    p.Value
                )
            );
        }
    }

    /// <summary>
    /// Gets the keys.
    /// </summary>
    public IEnumerable<int> Keys
        => Indices;

    /// <summary>
    /// Gets the values.
    /// </summary>
    public IEnumerable<double> Values
        => Scalars;

    double IReadOnlyDictionary<int, double>.this[int key]
        => GetTermScalar(key);

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public double this[int index]
        => GetTermScalar(index);


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector()
    {
        _vector = EmptyStorage;
        _nonZeroCount = 0;
        VSpaceDimensions = 0;

        Debug.Assert(IsValid());
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector(KeyValuePair<int, double> basisScalarPair)
    {
        if (basisScalarPair.Value.IsZero())
        {
            _vector = EmptyStorage;
            _nonZeroCount = 0;
            VSpaceDimensions = 0;
        }
        else
        {
            if (basisScalarPair.Key < 0)
                throw new ArgumentOutOfRangeException(
                    nameof(basisScalarPair),
                    "Basis index must be non-negative"
                );

            var scalarArray = new double[basisScalarPair.Key + 1];
            scalarArray[basisScalarPair.Key] = basisScalarPair.Value;

            _vector = new DenseVector(scalarArray);
            _nonZeroCount = 1;
            VSpaceDimensions = scalarArray.Length;
        }

        Debug.Assert(IsValid());
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector(IReadOnlyDictionary<int, double> idScalarDictionary)
        : this(CreateScalarArray(idScalarDictionary))
    {
    }

    /// <summary>
    /// Creates a vector from the given array, taking full ownership of it. Trailing zero
    /// components are trimmed and the non-zero components counted, so that
    /// <see cref="VSpaceDimensions"/> is one more than the largest non-zero index.
    /// </summary>
    /// <param name="scalarArray">The scalar array. The caller must not retain or mutate it.</param>
    private LinFloat64Vector(double[] scalarArray)
    {
        var nonZeroCount = 0;
        var lastIndex = -1;

        for (var i = 0; i < scalarArray.Length; i++)
        {
            if (scalarArray[i] == 0d) continue;

            nonZeroCount++;
            lastIndex = i;
        }

        if (lastIndex < 0)
        {
            // No non-zero components; normalize to the shared empty storage
            _vector = EmptyStorage;
            _nonZeroCount = 0;
            VSpaceDimensions = 0;
        }
        else if (lastIndex == scalarArray.Length - 1)
        {
            // Already trimmed; wrap the array without copying it
            _vector = new DenseVector(scalarArray);
            _nonZeroCount = nonZeroCount;
            VSpaceDimensions = scalarArray.Length;
        }
        else
        {
            // Trim the trailing zero components
            var trimmedArray = new double[lastIndex + 1];
            Array.Copy(scalarArray, trimmedArray, trimmedArray.Length);

            _vector = new DenseVector(trimmedArray);
            _nonZeroCount = nonZeroCount;
            VSpaceDimensions = trimmedArray.Length;
        }

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Creates a vector, taking full ownership of the given storage. The storage must be
    /// a dense vector that is not referenced anywhere else.
    /// </summary>
    /// <param name="vector">The dense storage. The caller must not retain or mutate it.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector(Vector<double> vector)
        : this(GetStorageData(vector))
    {
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        if (_nonZeroCount == 0)
            return VSpaceDimensions == 0 && _vector.Count == 0;

        if (VSpaceDimensions != _vector.Count)
            return false;

        var scalarArray = ScalarArray;

        // The last stored component is the largest non-zero index, so it can not be zero
        if (scalarArray[scalarArray.Length - 1] == 0d)
            return false;

        var nonZeroCount = 0;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];

            if (double.IsNaN(scalar))
                return false;

            if (scalar != 0d)
                nonZeroCount++;
        }

        return nonZeroCount == _nonZeroCount;
    }


    /// <summary>
    /// Gets the raw data array inside the given dense vector storage, without copying it.
    /// </summary>
    /// <param name="vector">The dense vector.</param>
    /// <returns>The internal data array of the dense storage.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static double[] GetStorageData(Vector<double> vector)
    {
        return vector.Storage is DenseVectorStorage<double> storage
            ? storage.Data
            : vector.ToArray();
    }

    /// <summary>
    /// Gets the raw data array of the internal dense storage of this vector, without
    /// copying it. The returned array must never be mutated.
    /// </summary>
    private double[] ScalarArray
        => GetStorageData(_vector);

    /// <summary>
    /// Validates that the given array of scalars contains no NaN values, and returns it.
    /// </summary>
    /// <param name="scalarArray">The scalar array.</param>
    /// <returns>The same array, if it contains no NaN values.</returns>
    private static double[] ToValidScalarArray(double[] scalarArray)
    {
        foreach (var scalar in scalarArray)
            if (double.IsNaN(scalar))
                throw new InvalidOperationException(
                    "NaN scalars are not allowed in a vector"
                );

        return scalarArray;
    }

    /// <summary>
    /// Converts a sparse term dictionary into a dense scalar array.
    /// </summary>
    /// <param name="indexScalarDictionary">The index scalar dictionary.</param>
    /// <returns>The dense scalar array.</returns>
    private static double[] CreateScalarArray(IReadOnlyDictionary<int, double> indexScalarDictionary)
    {
        if (indexScalarDictionary.Count == 0)
            return Array.Empty<double>();

        var scalarArray = new double[indexScalarDictionary.Keys.Max() + 1];

        foreach (var (index, scalar) in indexScalarDictionary)
            scalarArray[index] = scalar;

        return scalarArray;
    }

    /// <summary>
    /// Copies the internal storage into a fresh array of at least the given length,
    /// padded with zeros.
    /// </summary>
    /// <param name="length">The length.</param>
    /// <returns>The fresh padded copy of the internal storage.</returns>
    private double[] CopyStoragePaddedTo(int length)
    {
        var scalarArray = new double[Math.Max(length, VSpaceDimensions)];

        Array.Copy(ScalarArray, scalarArray, VSpaceDimensions);

        return scalarArray;
    }


    /// <summary>
    /// Determines whether this object is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearZero(double tolerance = Float64Utils.DefaultTolerance)
    {
        return L2Norm().IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly unit, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearUnit(double tolerance = Float64Utils.DefaultTolerance)
    {
        return L2NormSquared().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly orthonormal with, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearOrthonormalWith(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return IsNearUnit(tolerance) &&
               vector.IsNearUnit(tolerance) &&
               ESp(vector).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly orthonormal with unit, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearOrthonormalWithUnit(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        Debug.Assert(
            vector.IsNearUnit(tolerance)
        );

        return IsNearUnit(tolerance) &&
               ESp(vector).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly parallel to, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearParallelTo(LinBasisVector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        Debug.Assert(
            vector.IsNonZero
        );

        return GetAngleCosWithUnit(vector).Abs().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly parallel to, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearParallelTo(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return GetAngleCos(vector).Abs().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly parallel to unit, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearParallelToUnit(LinBasisVector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        Debug.Assert(
            vector.IsNonZero
        );

        return GetAngleCosWithUnit(vector).Abs().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly parallel to unit, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearParallelToUnit(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        Debug.Assert(
            vector.IsNearUnit(tolerance)
        );

        return GetAngleCosWithUnit(vector).Abs().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly opposite to, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearOppositeTo(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return GetAngleCos(vector).IsNearMinusOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly opposite to unit, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearOppositeToUnit(LinBasisVector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return GetAngleCosWithUnit(vector).IsNearMinusOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly opposite to unit, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearOppositeToUnit(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return GetAngleCosWithUnit(vector).IsNearMinusOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly orthogonal to, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearOrthogonalTo(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return ESp(vector).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this object is vector basis.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsVectorBasis(int basisIndex)
    {
        if (_nonZeroCount != 1)
            return false;

        var scalarArray = ScalarArray;

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d) continue;

            return i == basisIndex && scalar.IsOne();
        }

        return false;
    }

    /// <summary>
    /// Determines whether this object is nearly vector basis, within the given tolerance.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearVectorBasis(int basisIndex, double tolerance = 1e-12d)
    {
        var scalarArray = ScalarArray;

        var norm = 0d;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d) continue;

            norm +=
                i == basisIndex
                    ? (scalar - 1d).Square()
                    : scalar.Square();
        }

        return Math.Sqrt(norm).IsNearZero(tolerance);
    }


    /// <summary>
    /// Gets the copy by index.
    /// </summary>
    /// <param name="filterFunc">The filter func.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetCopyByIndex(Func<int, bool> filterFunc)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var resultArray = new double[scalarArray.Length];

        var nonZeroCount = 0;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d || !filterFunc(i)) continue;

            resultArray[i] = scalar;
            nonZeroCount++;
        }

        return nonZeroCount == 0
            ? Zero
            : new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Gets the copy by scalar.
    /// </summary>
    /// <param name="filterFunc">The filter func.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetCopyByScalar(Func<double, bool> filterFunc)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var resultArray = new double[scalarArray.Length];

        var nonZeroCount = 0;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d || !filterFunc(scalar)) continue;

            resultArray[i] = scalar;
            nonZeroCount++;
        }

        return nonZeroCount == 0
            ? Zero
            : new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Gets the copy by index scalar.
    /// </summary>
    /// <param name="filterFunc">The filter func.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetCopyByIndexScalar(Func<int, double, bool> filterFunc)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var resultArray = new double[scalarArray.Length];

        var nonZeroCount = 0;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d || !filterFunc(i, scalar)) continue;

            resultArray[i] = scalar;
            nonZeroCount++;
        }

        return nonZeroCount == 0
            ? Zero
            : new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Determines whether contains key.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsKey(int key)
    {
        return !IsZero &&
               (uint)key < (uint)VSpaceDimensions &&
               ScalarArray[key] != 0d;
    }

    /// <summary>
    /// Tries to get value; returns whether it succeeded.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetValue(int key, out double value)
    {
        if (!IsZero && (uint)key < (uint)VSpaceDimensions)
        {
            value = ScalarArray[key];

            if (value != 0d)
                return true;
        }

        value = 0d;
        return false;
    }


    /// <summary>
    /// Gets the index scalar dictionary.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IReadOnlyDictionary<int, double> GetIndexScalarDictionary()
    {
        var indexScalarDictionary = new Dictionary<int, double>(_nonZeroCount);

        var scalarArray = ScalarArray;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d) continue;

            indexScalarDictionary.Add(i, scalar);
        }

        return indexScalarDictionary;
    }

    /// <summary>
    /// Gets the terms.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64VectorTerm> GetTerms()
    {
        return IndexScalarPairs.Select(p =>
            p.Key.CreateLinTerm(p.Value)
        );
    }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinBasisVector> BasisVectors
        => Indices.Select(index => index.ToLinBasisVector());

    /// <summary>
    /// Gets the term scalar.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetTermScalar(int basisVectorIndex)
    {
        return (uint)basisVectorIndex < (uint)VSpaceDimensions
            ? ScalarArray[basisVectorIndex]
            : 0d;
    }

    /// <summary>
    /// Tries to get term scalar; returns whether it succeeded.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetTermScalar(int basisVectorIndex, out double scalar)
    {
        return TryGetValue(basisVectorIndex, out scalar);
    }

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetComponent(LinBasisVector axis)
    {
        return GetTermScalar(axis.Index) * axis.Sign;
    }

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="axisIndex">The axis index.</param>
    /// <param name="axisNegative">The axis negative.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetComponent(int axisIndex, bool axisNegative = false)
    {
        var component = GetTermScalar(axisIndex);

        return axisNegative ? -component : component;
    }

    /// <summary>
    /// Gets the sub vector.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetSubVector(int vSpaceDimensions)
    {
        if (vSpaceDimensions >= VSpaceDimensions)
            return this;

        if (vSpaceDimensions <= 0)
            return Zero;

        return new LinFloat64Vector(
            _vector.SubVector(0, vSpaceDimensions)
        );
    }


    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Negative()
    {
        return IsZero ? this : new LinFloat64Vector(-_vector);
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Times(double scalar)
    {
        if (IsZero || scalar.IsZero())
            return Zero;

        if (scalar.IsOne())
            return this;

        var scalarArray = ScalarArray;
        var resultArray = new double[scalarArray.Length];

        if (double.IsFinite(scalar))
        {
            // A finite scalar keeps zero components exactly zero
            for (var i = 0; i < scalarArray.Length; i++)
                resultArray[i] = scalarArray[i] * scalar;
        }
        else
        {
            // An infinite or NaN scalar: only non-zero terms are scaled, so that a
            // zero component never turns into NaN by multiplying zero with it
            for (var i = 0; i < scalarArray.Length; i++)
            {
                var s = scalarArray[i];

                resultArray[i] = s == 0d ? 0d : s * scalar;
            }
        }

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Divides the value.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Divide(double scalar)
    {
        if (IsZero || scalar.IsOne())
            return this;

        var scalarArray = ScalarArray;
        var resultArray = new double[scalarArray.Length];

        if (double.IsFinite(scalar) && scalar != 0d)
        {
            // A finite non-zero scalar keeps zero components exactly zero
            for (var i = 0; i < scalarArray.Length; i++)
                resultArray[i] = scalarArray[i] / scalar;
        }
        else
        {
            // A zero, infinite or NaN scalar: only non-zero terms are divided, so
            // that a zero component never turns into NaN by dividing zero by it
            for (var i = 0; i < scalarArray.Length; i++)
            {
                var s = scalarArray[i];

                resultArray[i] = s == 0d ? 0d : s / scalar;
            }
        }

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Divides this object by e norm squared.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector DivideByENormSquared()
    {
        var scalar = L2NormSquared();

        return Divide(scalar);
    }

    /// <summary>
    /// Divides this object by e norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector DivideByENorm()
    {
        var scalar = L2Norm();

        return Divide(scalar);
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        var scalarArray = ScalarArray;

        var sum = 0d;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];

            // Squares are non-negative and a zero square adds exactly zero
            sum += scalar * scalar;
        }

        return sum;
    }

    /// <summary>
    /// The Euclidean (L2) norm. Computed like <c>L2NormRobust</c>: the common case uses a
    /// single pass with the plain sum of squares; a second, rescaled pass is made only
    /// when the sum of squares leaves the range where it is accurate (very large or
    /// very small components).
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2Norm()
    {
        var scalarArray = ScalarArray;

        var sum = 0d;
        var maxAbs = 0d;

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var a = Math.Abs(scalarArray[i]);

            sum += a * a;

            if (a > maxAbs) maxAbs = a;
        }

        if (sum >= 1e-280 && sum <= double.MaxValue)
            return Math.Sqrt(sum);

        if (maxAbs == 0d || double.IsNaN(sum) || double.IsPositiveInfinity(maxAbs))
            return maxAbs == 0d ? 0d : Math.Sqrt(sum);

        var scaledSum = 0d;
        for (var i = 0; i < scalarArray.Length; i++)
        {
            var a = scalarArray[i] / maxAbs;

            scaledSum += a * a;
        }

        return maxAbs * Math.Sqrt(scaledSum);
    }

    /// <summary>
    /// Adds the value.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Add(LinFloat64VectorTerm vector2)
    {
        if (IsZero)
            return vector2.ToLinVector();

        if (vector2.IsZero)
            return this;

        var index = vector2.BasisVector.Index;

        var resultArray = CopyStoragePaddedTo(index + 1);
        resultArray[index] += vector2.ScalarValue;

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Adds the value.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Add(LinFloat64Vector vector2)
    {
        if (IsZero)
            return vector2;

        if (vector2.IsZero)
            return this;

        if (VSpaceDimensions == vector2.VSpaceDimensions)
            return new LinFloat64Vector(_vector + vector2._vector);

        var leftScalarArray = ScalarArray;
        var rightScalarArray = vector2.ScalarArray;

        var resultArray = new double[
            Math.Max(leftScalarArray.Length, rightScalarArray.Length)
        ];

        Array.Copy(leftScalarArray, resultArray, leftScalarArray.Length);

        for (var i = 0; i < rightScalarArray.Length; i++)
            resultArray[i] += rightScalarArray[i];

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Subtracts the value.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Subtract(LinBasisVector vector2)
    {
        if (IsZero)
            return vector2.Negative().ToLinVector();

        if (vector2.IsZero)
            return this;

        return Subtract(vector2.ToLinVector());
    }

    /// <summary>
    /// Subtracts the value.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Subtract(LinFloat64VectorTerm vector2)
    {
        if (IsZero)
            return vector2.Negative().ToLinVector();

        if (vector2.IsZero)
            return this;

        var index = vector2.BasisVector.Index;

        var resultArray = CopyStoragePaddedTo(index + 1);
        resultArray[index] -= vector2.ScalarValue;

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Subtracts the value.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector Subtract(LinFloat64Vector vector2)
    {
        if (IsZero)
            return vector2.Negative();

        if (vector2.IsZero)
            return this;

        if (VSpaceDimensions == vector2.VSpaceDimensions)
            return new LinFloat64Vector(_vector - vector2._vector);

        var leftScalarArray = ScalarArray;
        var rightScalarArray = vector2.ScalarArray;

        var resultArray = new double[
            Math.Max(leftScalarArray.Length, rightScalarArray.Length)
        ];

        Array.Copy(leftScalarArray, resultArray, leftScalarArray.Length);

        for (var i = 0; i < rightScalarArray.Length; i++)
            resultArray[i] -= rightScalarArray[i];

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Computes the component times.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ComponentTimes(LinFloat64Vector vector2)
    {
        if (IsZero || vector2.IsZero)
            return Zero;

        var leftScalarArray = ScalarArray;
        var rightScalarArray = vector2.ScalarArray;

        var count = Math.Min(leftScalarArray.Length, rightScalarArray.Length);
        var resultArray = new double[count];

        for (var i = 0; i < count; i++)
        {
            // Only pairs of non-zero components contribute a term, so that a
            // zero component never turns into NaN by multiplying zero with
            // infinity or NaN
            if (leftScalarArray[i] == 0d || rightScalarArray[i] == 0d)
                continue;

            resultArray[i] = leftScalarArray[i] * rightScalarArray[i];
        }

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Computes the Euclidean scalar product.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ESp(LinBasisVector axis)
    {
        return GetTermScalar(axis.Index) * axis.Sign;
    }

    /// <summary>
    /// Computes the Euclidean scalar product.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ESp(LinFloat64VectorTerm vector2)
    {
        var scalar2 = vector2.ScalarValue;

        return TryGetTermScalar(vector2.BasisVector.Index, out var scalar1)
            ? scalar1 * scalar2
            : 0d;
    }

    /// <summary>
    /// Computes the Euclidean scalar product.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ESp(LinFloat64Vector vector2)
    {
        if (IsZero || vector2.IsZero)
            return 0d;

        var leftScalarArray = ScalarArray;
        var rightScalarArray = vector2.ScalarArray;

        var count = Math.Min(leftScalarArray.Length, rightScalarArray.Length);

        var sum = 0d;
        for (var i = 0; i < count; i++)
        {
            // Only pairs of non-zero components are multiplied, so that a zero
            // component never turns into NaN by multiplying zero with infinity
            var scalar1 = leftScalarArray[i];
            if (scalar1 == 0d) continue;

            var scalar2 = rightScalarArray[i];
            if (scalar2 == 0d) continue;

            sum += scalar1 * scalar2;
        }

        return sum;
    }

    /// <summary>
    /// Rejects this object on vector.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector RejectOnVector(LinBasisVector vector2)
    {
        if (vector2.IsZero)
            return this;

        var index = vector2.Index;

        if ((uint)index >= (uint)VSpaceDimensions || ScalarArray[index] == 0d)
            return this;

        var resultArray = new double[VSpaceDimensions];
        Array.Copy(ScalarArray, resultArray, VSpaceDimensions);
        resultArray[index] = 0d;

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Rejects this object on unit vector.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector RejectOnUnitVector(LinBasisVector vector2)
    {
        Debug.Assert(vector2.IsNonZero);

        if (vector2.IsZero)
            return this;

        var index = vector2.Index;

        if ((uint)index >= (uint)VSpaceDimensions || ScalarArray[index] == 0d)
            return this;

        var resultArray = new double[VSpaceDimensions];
        Array.Copy(ScalarArray, resultArray, VSpaceDimensions);
        resultArray[index] = 0d;

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Converts this object to a scalar array.
    /// </summary>
    /// <returns>The result.</returns>
    public double[] ToScalarArray()
    {
        var scalarArray = new double[VSpaceDimensions];

        Array.Copy(ScalarArray, scalarArray, VSpaceDimensions);

        return scalarArray;
    }

    /// <summary>
    /// Converts this object to a scalar array.
    /// </summary>
    /// <param name="length">The length.</param>
    /// <returns>The result.</returns>
    public double[] ToScalarArray(int length)
    {
        Debug.Assert(
            length >= VSpaceDimensions
        );

        var scalarArray = new double[length];

        Array.Copy(ScalarArray, scalarArray, VSpaceDimensions);

        return scalarArray;
    }

    /// <summary>
    /// Converts this object to a math net vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Vector<double> ToMathNetVector()
    {
        return Vector<double>.Build.DenseOfArray(ScalarArray);
    }

    /// <summary>
    /// Converts this object to a math net vector.
    /// </summary>
    /// <param name="length">The length.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Vector<double> ToMathNetVector(int length)
    {
        return Vector<double>.Build.DenseOfArray(ToScalarArray(length));
    }


    /// <summary>
    /// Converts this object to a x ga vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector ToXGaVector()
    {
        var idScalarDictionary =
            GetIndexScalarDictionary().ToDictionary(
                p => p.Key.ToUnitIndexSet(),
                p => p.Value
            );

        return XGaFloat64Processor.Euclidean.Vector(idScalarDictionary);
    }

    /// <summary>
    /// Converts this object to a x ga vector.
    /// </summary>
    /// <param name="processor">The processor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector ToXGaVector(XGaFloat64Processor processor)
    {
        var idScalarDictionary =
            GetIndexScalarDictionary().ToDictionary(
                p => p.Key.ToUnitIndexSet(),
                p => p.Value
            );

        return processor.Vector(idScalarDictionary);
    }

    /// <summary>
    /// Converts this object to a linear vector composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer ToLinVectorComposer()
    {
        return LinFloat64VectorComposer.Create().SetVector(this);
    }

    /// <summary>
    /// Negates this object to linear vector composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer NegativeToLinVectorComposer()
    {
        return LinFloat64VectorComposer.Create().SetVectorNegative(this);
    }

    /// <summary>
    /// Converts this object to a linear vector composer.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer ToLinVectorComposer(double scalingFactor)
    {
        return LinFloat64VectorComposer.Create().SetVector(this, scalingFactor);
    }


    /// <summary>
    /// Gets the angle cos.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetAngleCos(LinFloat64Vector vector2)
    {
        var uvDot = ESp(vector2);

        var norm1 = L2Norm();
        var norm2 = vector2.L2Norm();

        if (norm1.IsZero() || norm2.IsZero())
            return 0d;

        // A single division keeps the cosine exact for parallel vectors; the
        // two-step division is used only when the norm product overflows
        var norm = norm1 * norm2;

        // When the norm product overflows, the dot product may overflow as
        // well and inf / inf-style divisions clamp to a garbage +/-1.
        // Normalize both vectors first: the angle is scale-invariant and the
        // dot product of unit vectors cannot overflow.
        var angleCos =
            norm.IsFinite()
                ? uvDot / norm
                : DivideByENorm().ESp(vector2.DivideByENorm());

        return Float64Utils.Clamp(
            angleCos,
            -1, 1
        );
    }

    /// <summary>
    /// Gets the angle cos with unit.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetAngleCosWithUnit(LinBasisVector vector2)
    {
        Debug.Assert(
            vector2.Sign.IsNotZero
        );

        var norm = L2Norm();

        return norm.IsZero()
            ? 0d
            : Float64Utils.Clamp(ESp(vector2) / norm, -1, 1);
    }

    /// <summary>
    /// Gets the angle cos with unit.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetAngleCosWithUnit(LinFloat64Vector vector2)
    {
        Debug.Assert(
            vector2.IsNearUnit()
        );

        var norm = L2Norm();

        return norm.IsZero()
            ? 0d
            : Float64Utils.Clamp(ESp(vector2) / norm, -1, 1);
    }

    /// <summary>
    /// Gets the unit vectors angle cos.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetUnitVectorsAngleCos(LinFloat64Vector vector2)
    {
        return Float64Utils.Clamp(ESp(vector2), -1, 1);
    }


    /// <summary>
    /// Gets the angle with unit.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetAngleWithUnit(LinBasisVector vector2)
    {
        return GetAngle(vector2.ToLinVector());
    }

    /// <summary>
    /// Gets the angle with unit.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetAngleWithUnit(LinFloat64Vector vector2)
    {
        var (cosAngle, sinAngle) = LinFloat64AngleUtils.GetAngleCosSin(ScalarArray, vector2.ScalarArray);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// Gets the unit vectors angle.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetUnitVectorsAngle(LinFloat64Vector vector2)
    {
        var (cosAngle, sinAngle) = LinFloat64AngleUtils.GetAngleCosSin(ScalarArray, vector2.ScalarArray);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// Gets the angle.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <param name="assumeUnitVectors">The assume unit vectors.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetAngle(LinFloat64Vector vector2, bool assumeUnitVectors)
    {
        var (cosAngle, sinAngle) = LinFloat64AngleUtils.GetAngleCosSin(ScalarArray, vector2.ScalarArray);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// Gets the angle.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetAngle(LinFloat64Vector vector2)
    {
        var (cosAngle, sinAngle) = LinFloat64AngleUtils.GetAngleCosSin(ScalarArray, vector2.ScalarArray);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// Converts this object to a diagonal linear unilinear map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap ToDiagonalLinUnilinearMap()
    {
        var indexVectorDictionary =
            this.ToDictionary(
                p => p.Key,
                p => CreateScaledBasis(p.Key, p.Value)
            );

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Converts this object to an array.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    public double[] ToArray(int vSpaceDimensions)
    {
        if (vSpaceDimensions < VSpaceDimensions)
            throw new ArgumentException(nameof(vSpaceDimensions));

        var array = new double[vSpaceDimensions];

        Array.Copy(ScalarArray, array, VSpaceDimensions);

        return array;
    }


    /// <summary>
    /// Computes the vector e inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector VectorEInverse()
    {
        return Divide(ESp(this));
    }


    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="scalarMapping">The scalar mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapScalars(Func<double, double> scalarMapping)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var resultArray = new double[scalarArray.Length];

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];

            // Only non-zero terms are mapped, exactly as in the sparse
            // term-dictionary representation
            resultArray[i] = scalar == 0d ? 0d : scalarMapping(scalar);
        }

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="scalarMapping">The scalar mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapScalars(Func<int, double, double> scalarMapping)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var resultArray = new double[scalarArray.Length];

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];

            // Only non-zero terms are mapped, exactly as in the sparse
            // term-dictionary representation
            resultArray[i] = scalar == 0d ? 0d : scalarMapping(i, scalar);
        }

        return new LinFloat64Vector(resultArray);
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="basisMapping">The basis mapping.</param>
    /// <param name="simplify">The simplify.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapBasisVectors(Func<int, int> basisMapping, bool simplify = true)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var indexScalarDictionary = new Dictionary<int, double>();

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d) continue;

            var index = basisMapping(i);

            indexScalarDictionary[index] =
                indexScalarDictionary.GetValueOrDefault(index) + scalar;
        }

        return Create(indexScalarDictionary);
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="basisMapping">The basis mapping.</param>
    /// <param name="simplify">The simplify.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapBasisVectors(Func<int, double, int> basisMapping, bool simplify = true)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var indexScalarDictionary = new Dictionary<int, double>();

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d) continue;

            var index = basisMapping(i, scalar);

            indexScalarDictionary[index] =
                indexScalarDictionary.GetValueOrDefault(index) + scalar;
        }

        return Create(indexScalarDictionary);
    }

    /// <summary>
    /// Maps the terms.
    /// </summary>
    /// <param name="termMapping">The term mapping.</param>
    /// <param name="simplify">The simplify.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapTerms(Func<int, double, KeyValuePair<int, double>> termMapping, bool simplify = true)
    {
        if (IsZero)
            return Zero;

        var scalarArray = ScalarArray;
        var indexScalarDictionary = new Dictionary<int, double>();

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d) continue;

            var term = termMapping(i, scalar);

            indexScalarDictionary[term.Key] =
                indexScalarDictionary.GetValueOrDefault(term.Key) + term.Value;
        }

        return Create(indexScalarDictionary);
    }


    /// <summary>
    /// Gets the bisector.
    /// </summary>
    /// <param name="v2">The second vector.</param>
    /// <param name="assumeEqualNormVectors">The assume equal norm vectors.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetBisector(LinFloat64Vector v2, bool assumeEqualNormVectors = false)
    {
        // For equal-norm vectors the bisector direction is this + v2; for
        // general vectors both must be normalized first, otherwise the
        // bisector is skewed towards the larger vector (the parameter was
        // ignored before and the result could be off by large angles)
        var bisector = assumeEqualNormVectors
            ? this + v2
            : DivideByENorm() + v2.DivideByENorm();

        return bisector.Times(0.5d);
    }

    /// <summary>
    /// Gets the unit bisector.
    /// </summary>
    /// <param name="v2">The second vector.</param>
    /// <param name="assumeEqualNormVectors">The assume equal norm vectors.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetUnitBisector(LinFloat64Vector v2, bool assumeEqualNormVectors = false)
    {
        var bisector = assumeEqualNormVectors
            ? this + v2
            : DivideByENorm() + v2.DivideByENorm();

        return bisector.DivideByENorm();
    }

    /// <summary>
    /// Gets the unit normal.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetUnitNormal()
    {
        // The rejection of the basis vector nearest to being orthogonal to this vector
        var scalarArray = ScalarArray;
        var n = Math.Max(2, scalarArray.Length);

        var norm = L2Norm();

        if (norm == 0d) return CreateBasis(1);

        var minIndex = 0;
        var minScalar = double.PositiveInfinity;

        for (var i = 0; i < n; i++)
        {
            var scalar = i < scalarArray.Length ? Math.Abs(scalarArray[i]) : 0d;

            if (scalar >= minScalar) continue;

            minIndex = i;
            minScalar = scalar;
        }

        if (minScalar == 0d) return CreateBasis(minIndex);

        var u = scalarArray[minIndex] / norm;
        var normalArray = new double[n];

        for (var i = 0; i < n; i++)
            normalArray[i] = -u * (scalarArray[i] / norm);

        normalArray[minIndex] += 1d;

        return Create(normalArray).DivideByENorm();
    }


    /// <summary>
    /// Gets the distance squared to point.
    /// </summary>
    /// <param name="point2">The second point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetDistanceSquaredToPoint(LinFloat64Vector point2)
    {
        var leftScalarArray = ScalarArray;
        var rightScalarArray = point2.ScalarArray;

        var count = Math.Max(leftScalarArray.Length, rightScalarArray.Length);

        var sum = 0d;
        for (var i = 0; i < count; i++)
        {
            var diff =
                (i < leftScalarArray.Length ? leftScalarArray[i] : 0d) -
                (i < rightScalarArray.Length ? rightScalarArray[i] : 0d);

            sum += diff * diff;
        }

        return sum;
    }

    /// <summary>
    /// Gets the distance to point.
    /// </summary>
    /// <param name="point2">The second point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetDistanceToPoint(LinFloat64Vector point2)
    {
        var leftScalarArray = ScalarArray;
        var rightScalarArray = point2.ScalarArray;

        var count = Math.Max(leftScalarArray.Length, rightScalarArray.Length);

        // First pass: the largest magnitude difference, for a scaled second
        // pass that neither overflows nor underflows
        var maxDiff = 0d;
        for (var i = 0; i < count; i++)
        {
            var diff =
                (i < leftScalarArray.Length ? leftScalarArray[i] : 0d) -
                (i < rightScalarArray.Length ? rightScalarArray[i] : 0d);

            var diffMagnitude = Math.Abs(diff);

            if (double.IsNaN(diffMagnitude))
                return double.NaN;

            if (diffMagnitude > maxDiff)
                maxDiff = diffMagnitude;
        }

        if (maxDiff == 0d || double.IsInfinity(maxDiff))
            return maxDiff;

        var sum = 0d;
        for (var i = 0; i < count; i++)
        {
            var diff =
                ((i < leftScalarArray.Length ? leftScalarArray[i] : 0d) -
                 (i < rightScalarArray.Length ? rightScalarArray[i] : 0d)) / maxDiff;

            sum += diff * diff;
        }

        return maxDiff * Math.Sqrt(sum);
    }

    /// <summary>
    /// Converts this object to a unit linear vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ToUnitLinVector()
    {
        var length = L2Norm();

        return length.IsZero() ? Zero : Divide(length);
    }

    /// <summary>
    /// Gets the component vectors.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64Vector> GetComponentVectors()
    {
        foreach (var (index, scalar) in IndexScalarPairs)
        {
            yield return CreateScaledBasis(index, scalar);
        }
    }

    /// <summary>
    /// Computes the vector negative unit.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector VectorNegativeUnit()
    {
        var length = L2Norm();

        return length.IsZero() ? Zero : Divide(-length);
    }

    /// <summary>
    /// Computes the dot product of the vectors.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double VectorDot(LinFloat64Vector vector2)
    {
        return ESp(vector2);
    }

    /// <summary>
    /// Computes the dot product of the vectors.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double VectorDot(LinBasisVector vector2)
    {
        return GetTermScalar(vector2.Index) * vector2.Sign;
    }


    /// <summary>
    /// Projects this object on unit vector.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ProjectOnUnitVector(LinFloat64Vector vector2)
    {
        Debug.Assert(
            vector2.IsNearUnit()
        );

        return vector2.Times(ESp(vector2));
    }

    /// <summary>
    /// Projects this object on vector.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ProjectOnVector(LinFloat64Vector vector2)
    {
        var uuDot = vector2.L2NormSquared();
        var xuDot = ESp(vector2);

        return vector2.Times(xuDot / uuDot);
    }

    /// <summary>
    /// Rejects this object on unit vector.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector RejectOnUnitVector(LinFloat64Vector vector2)
    {
        Debug.Assert(
            vector2.IsNearUnit()
        );

        return Subtract(
            vector2.Times(
                ESp(vector2)
            )
        );
    }

    /// <summary>
    /// Rejects this object on vector.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector RejectOnVector(LinFloat64Vector vector2)
    {
        var uuDot = vector2.L2NormSquared();
        var xuDot = ESp(vector2);

        return Subtract(
            vector2.Times(xuDot / uuDot)
        );
    }

    /// <summary>
    /// Reflects this object on unit vector.
    /// </summary>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ReflectOnUnitVector(LinFloat64Vector vector2)
    {
        Debug.Assert(
            vector2.IsNearUnit()
        );

        return vector2.Times(
            2d * ESp(vector2)
        ).Subtract(this);
    }

    /// <summary>
    /// Reflects this object on unit normal hyper plane.
    /// </summary>
    /// <param name="unitNormal">The unit normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ReflectOnUnitNormalHyperPlane(LinFloat64Vector unitNormal)
    {
        Debug.Assert(
            unitNormal.IsNearUnit()
        );

        return Subtract(
            unitNormal.Times(
                2d * ESp(unitNormal)
            )
        );
    }

    /// <summary>
    /// Rotates this object to unit vector.
    /// </summary>
    /// <param name="unitVector">The unit vector.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector RotateToUnitVector(LinFloat64Vector unitVector, ILinFloat64Angle angle)
    {
        Debug.Assert(
            IsNearUnit() &&
            unitVector.IsNearUnit()
        );

        // Create a unit normal to u in the u-v rotational plane
        var v1 = unitVector.Subtract(Times(unitVector.VectorDot(this)));
        var v1Length = v1.L2Norm();

        Debug.Assert(
            !v1Length.IsNearZero()
        );

        // Compute a rotated version of v in the u-v rotational plane by the given angle
        return Times(angle.CosValue).Add(v1.Times(angle.SinValue / v1Length));
    }

    /// <summary>
    /// Rotates this object from unit vector.
    /// </summary>
    /// <param name="unitVector">The unit vector.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector RotateFromUnitVector(LinFloat64Vector unitVector, ILinFloat64Angle angle)
    {
        Debug.Assert(
            unitVector.IsNearUnit() &&
            IsNearUnit()
        );

        // Create a unit normal to u in the u-v rotational plane
        var v1 = Subtract(unitVector.Times(VectorDot(unitVector)));
        var v1Length = v1.L2Norm();

        Debug.Assert(
            !v1Length.IsNearZero()
        );

        // Compute a rotated version of v in the u-v rotational plane by the given angle
        return unitVector
            .Times(angle.CosValue)
            .Add(v1.Times(angle.SinValue / v1Length));
    }


    /// <summary>
    /// Converts this object to a linear vector 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D ToLinVector2D()
    {
        return LinFloat64Vector2D.Create(X, Y);
    }

    /// <summary>
    /// Converts this object to a linear vector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ToLinVector3D()
    {
        return LinFloat64Vector3D.Create(X, Y, Z);
    }

    /// <summary>
    /// Converts this object to a linear vector 4-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion ToLinVector4D()
    {
        return LinFloat64Quaternion.Create(W, X, Y, Z);
    }

    /// <summary>
    /// Tries to this object to axis.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<bool, double, LinBasisVector> TryToAxis()
    {
        if (Count != 1)
            return new Tuple<bool, double, LinBasisVector>(
                false,
                0d,
                LinBasisVector.Px
            );

        var scalarArray = ScalarArray;

        for (var i = 0; i < scalarArray.Length; i++)
        {
            var scalar = scalarArray[i];
            if (scalar == 0d) continue;

            return new Tuple<bool, double, LinBasisVector>(
                true,
                scalar.Abs(),
                LinBasisVector.Create(i, scalar < 0)
            );
        }

        return new Tuple<bool, double, LinBasisVector>(
            false,
            0d,
            LinBasisVector.Px
        );
    }

    /// <summary>
    /// Tries to this object to near axis.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<bool, double, LinBasisVector> TryToNearAxis(double tolerance = Float64Utils.DefaultTolerance)
    {
        return GetCopyByScalar(s => !s.IsNearZero(tolerance)).TryToAxis();
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<KeyValuePair<int, double>> GetEnumerator()
    {
        var scalarArray = ScalarArray;

        for (var i = 0; i < scalarArray.Length; i++)
            if (scalarArray[i] != 0d)
                yield return new KeyValuePair<int, double>(i, scalarArray[i]);
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return BasisScalarPairs
            .OrderBy(p => p.Key.Index)
            .Select(p => $"({p.Value:G}){p.Key}")
            .ConcatenateText(" + ");
    }

}

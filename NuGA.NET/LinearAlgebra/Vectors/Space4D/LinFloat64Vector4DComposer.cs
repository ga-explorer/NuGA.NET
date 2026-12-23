using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space4D;

/// <summary>
/// A mutable builder that accumulates terms and produces a vector 4-D.
/// </summary>
public sealed class LinFloat64Vector4DComposer :
    IQuad<double>
{
    /// <summary>
    /// Creates a vector 4-D composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4DComposer Create()
    {
        return new LinFloat64Vector4DComposer();
    }

    /// <summary>
    /// Creates a vector 4-D composer.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <param name="w">The w component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4DComposer Create(double x, double y, double z, double w)
    {
        return new LinFloat64Vector4DComposer(x, y, z, w);
    }

    /// <summary>
    /// Creates a vector 4-D composer.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4DComposer Create(IQuad<double> vector)
    {
        return new LinFloat64Vector4DComposer(
            vector.Item1,
            vector.Item2,
            vector.Item3,
            vector.Item4
        );
    }


    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X { get; set; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y { get; set; }

    /// <summary>
    /// Gets the z component.
    /// </summary>
    public double Z { get; set; }

    /// <summary>
    /// Gets the w component.
    /// </summary>
    public double W { get; set; }

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public double Item1
        => X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2
        => Y;

    /// <summary>
    /// Gets the third item.
    /// </summary>
    public double Item3
        => Z;

    /// <summary>
    /// Gets the fourth item.
    /// </summary>
    public double Item4
        => W;

    /// <summary>
    /// Gets a value indicating whether this object is zero.
    /// </summary>
    public bool IsZero
        => X.IsZero() && Y.IsZero() && Z.IsZero() && W.IsZero();

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public double this[int index]
    {
        get => index switch
        {
            0 => X,
            1 => Y,
            2 => Z,
            3 => W,
            _ => 0
        };
        set
        {
            Debug.Assert(value.IsValid());

            if (index == 0)
                X = value;
            else if (index == 1)
                Y = value;
            else if (index == 2)
                Z = value;
            else if (index == 3)
                W = value;
            else
                throw new IndexOutOfRangeException();
        }
    }

    /// <summary>
    /// Gets the index scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<int, double>> IndexScalarPairs
    {
        get
        {
            if (!X.IsZero())
                yield return new KeyValuePair<int, double>(0, X);

            if (!Y.IsZero())
                yield return new KeyValuePair<int, double>(1, Y);

            if (!Z.IsZero())
                yield return new KeyValuePair<int, double>(2, Z);

            if (!W.IsZero())
                yield return new KeyValuePair<int, double>(3, W);
        }
    }

    /// <summary>
    /// Gets the basis blade scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<LinBasisVector, double>> BasisBladeScalarPairs
        => IndexScalarPairs.Select(p =>
            new KeyValuePair<LinBasisVector, double>(
                p.Key.ToLinBasisVector(),
                p.Value
            )
        );


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector4DComposer"/> type.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64Vector4DComposer()
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector4DComposer"/> type.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <param name="w">The w component.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64Vector4DComposer(double x, double y, double z, double w)
    {
        X = x;
        Y = y;
        Z = z;
        W = w;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return X.IsValid() && Y.IsValid() && Z.IsValid() && W.IsValid();
    }

    /// <summary>
    /// Clears the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer Clear()
    {
        X = 0;
        Y = 0;
        Z = 0;
        W = 0;

        return this;
    }

    /// <summary>
    /// Clears the term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer ClearTerm(int index)
    {
        if (index == 0)
            X = 0;
        else if (index == 1)
            Y = 0;
        else if (index == 2)
            Z = 0;
        else if (index == 3)
            W = 0;
        else
            throw new IndexOutOfRangeException();

        return this;
    }


    /// <summary>
    /// Gets the term scalar value.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetTermScalarValue(int basisBlade)
    {
        return basisBlade switch
        {
            0 => X,
            1 => Y,
            2 => Z,
            3 => W,
            _ => 0
        };
    }

    /// <summary>
    /// Removes the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer RemoveTerm(int basisBlade)
    {
        this[basisBlade] = 0;

        return this;
    }


    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer SetTerm(int basisBlade, double scalar)
    {
        this[basisBlade] = scalar;

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector4DComposer SetVector(IQuad<double> vector)
    {
        X = vector.Item1;
        Y = vector.Item2;
        Z = vector.Item3;
        W = vector.Item4;

        return this;
    }

    /// <summary>
    /// Sets the vector negative.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector4DComposer SetVectorNegative(IQuad<double> vector)
    {
        X = -vector.Item1;
        Y = -vector.Item2;
        Z = -vector.Item3;
        W = -vector.Item4;

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector4DComposer SetVector(IQuad<double> vector, double scalingFactor)
    {
        X = scalingFactor * vector.Item1;
        Y = scalingFactor * vector.Item2;
        Z = scalingFactor * vector.Item3;
        W = scalingFactor * vector.Item4;

        return this;
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer AddTerm(int basisBlade, double scalar)
    {
        this[basisBlade] += scalar;

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer AddVector(IQuad<double> vector)
    {
        X += vector.Item1;
        Y += vector.Item2;
        Z += vector.Item3;
        W += vector.Item4;

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer AddVector(IQuad<double> vector, double scalingFactor)
    {
        X += scalingFactor * vector.Item1;
        Y += scalingFactor * vector.Item2;
        Z += scalingFactor * vector.Item3;
        W += scalingFactor * vector.Item4;

        return this;
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer SubtractTerm(int basisBlade, double scalar)
    {
        this[basisBlade] -= scalar;

        return this;
    }

    /// <summary>
    /// Subtracts the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer SubtractVector(IQuad<double> vector)
    {
        X -= vector.Item1;
        Y -= vector.Item2;
        Z -= vector.Item3;
        W -= vector.Item4;

        return this;
    }

    /// <summary>
    /// Subtracts the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer SubtractVector(IQuad<double> vector, double scalingFactor)
    {
        X -= scalingFactor * vector.Item1;
        Y -= scalingFactor * vector.Item2;
        Z -= scalingFactor * vector.Item3;
        W -= scalingFactor * vector.Item4;

        return this;
    }


    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer SetTerm(LinBasisVector basisBlade)
    {
        if (basisBlade.IsZero)
            return RemoveTerm(basisBlade.Index);

        var scalar = basisBlade.IsPositive
            ? 1d : -1d;

        return SetTerm(
            basisBlade.Index,
            scalar
        );
    }


    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer AddTerm(int basisBlade, double scalar1, double scalar2)
    {
        this[basisBlade] += scalar1 * scalar2;

        return this;
    }


    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer SubtractTerm(int basisBlade, double scalar1, double scalar2)
    {
        this[basisBlade] -= scalar1 * scalar2;

        return this;
    }


    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector4DComposer MapScalars(Func<double, double> mappingFunction)
    {
        X = mappingFunction(X);
        Y = mappingFunction(Y);
        Z = mappingFunction(Z);
        W = mappingFunction(W);

        return this;
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector4DComposer MapScalars(Func<int, double, double> mappingFunction)
    {
        X = mappingFunction(0, X);
        Y = mappingFunction(1, Y);
        Z = mappingFunction(2, Z);
        W = mappingFunction(3, W);

        return this;
    }

    //public Float64Tuple4DComposer MapBasisVectors(Func<int, int> mappingFunction)
    //{
    //    if (_indexScalarDictionary.Count == 0) return this;

    //    var idScalarDictionary = new Dictionary<int, double>();

    //    foreach (var (id, scalar) in _indexScalarDictionary)
    //    {
    //        var id1 = mappingFunction(id);

    //        if (idScalarDictionary.TryGetValue(id1, out var scalar2))
    //        {
    //            var scalar1 = scalar2 + scalar;

    //            if (!scalar1.IsValid())
    //                throw new InvalidOperationException();

    //            if (scalar1.IsZero())
    //                idScalarDictionary.Remove(id1);
    //            else
    //                idScalarDictionary[id1] = scalar1;
    //        }
    //        else
    //        {
    //            idScalarDictionary.Add(id1, scalar);
    //        }
    //    }

    //    _indexScalarDictionary = idScalarDictionary;

    //    return this;
    //}

    //public Float64Tuple4DComposer MapBasisVectors(Func<int, double, int> mappingFunction)
    //{
    //    if (_indexScalarDictionary.Count == 0) return this;

    //    var idScalarDictionary = new Dictionary<int, double>();

    //    foreach (var (id, scalar) in _indexScalarDictionary)
    //    {
    //        var id1 = mappingFunction(id, scalar);

    //        if (idScalarDictionary.TryGetValue(id1, out var scalar2))
    //        {
    //            var scalar1 = scalar2 + scalar;

    //            if (!scalar1.IsValid())
    //                throw new InvalidOperationException();

    //            if (scalar1.IsZero())
    //                idScalarDictionary.Remove(id1);
    //            else
    //                idScalarDictionary[id1] = scalar1;
    //        }
    //        else
    //        {
    //            idScalarDictionary.Add(id1, scalar);
    //        }
    //    }

    //    _indexScalarDictionary = idScalarDictionary;

    //    return this;
    //}

    //public Float64Tuple4DComposer MapTerms(Func<int, double, KeyValuePair<int, double>> mappingFunction)
    //{
    //    if (_indexScalarDictionary.Count == 0) return this;

    //    var idScalarDictionary = new Dictionary<int, double>();

    //    foreach (var (id, scalar) in _indexScalarDictionary)
    //    {
    //        var term1 = mappingFunction(id, scalar);

    //        if (term1.Value.IsZero())
    //            continue;

    //        if (idScalarDictionary.TryGetValue(term1.Key, out var scalar2))
    //        {
    //            var scalar1 = scalar2 + term1.Value;

    //            if (!scalar1.IsValid())
    //                throw new InvalidOperationException();

    //            if (scalar1.IsZero())
    //                idScalarDictionary.Remove(term1.Key);
    //            else
    //                idScalarDictionary[term1.Key] = scalar1;
    //        }
    //        else
    //        {
    //            idScalarDictionary.Add(term1.Key, term1.Value);
    //        }
    //    }

    //    _indexScalarDictionary = idScalarDictionary;

    //    return this;
    //}


    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer Negative()
    {
        X = -X;
        Y = -Y;
        Z = -Z;
        W = -W;

        return this;
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer Times(double scalarFactor)
    {
        X = scalarFactor * X;
        Y = scalarFactor * Y;
        Z = scalarFactor * Z;
        W = scalarFactor * W;

        return this;
    }

    /// <summary>
    /// Divides the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4DComposer Divide(double scalarFactor)
    {
        scalarFactor = 1d / scalarFactor;

        X = scalarFactor * X;
        Y = scalarFactor * Y;
        Z = scalarFactor * Z;
        W = scalarFactor * W;

        return this;
    }

    /// <summary>
    /// Computes the squared Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ENormSquared()
    {
        return X * X + Y * Y + Z * Z + W * W;
    }

    /// <summary>
    /// Computes the Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ENorm()
    {
        return Float64Utils.Hypot(X, Y, Z, W);
    }


    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D GetVector()
    {
        return LinFloat64Vector4D.Create(X, Y, Z, W);
    }

}
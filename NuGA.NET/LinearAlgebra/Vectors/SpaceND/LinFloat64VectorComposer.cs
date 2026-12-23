using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.SpaceND;

using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// A mutable builder of <see cref="LinFloat64Vector"/>: terms are set, added or subtracted in
/// place (zeros are removed as they appear) and <see cref="GetLinVector"/> returns the result.
/// </summary>
/// <remarks>
/// <see cref="GetLinVector"/> transfers the accumulated storage to the returned vector and leaves
/// the composer empty, so later edits of the composer can never change a returned vector.
/// </remarks>
public sealed class LinFloat64VectorComposer :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Creates a vector composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorComposer Create()
    {
        return new LinFloat64VectorComposer();
    }

    /// <summary>
    /// Creates a vector composer.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorComposer Create(int index, double scalar)
    {
        return new LinFloat64VectorComposer().SetTerm(index, scalar);
    }

    /// <summary>
    /// Creates a vector composer.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorComposer Create(RealVector vector)
    {
        return new LinFloat64VectorComposer().SetVector(vector);
    }

    /// <summary>
    /// Creates a vector composer.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorComposer Create(LinFloat64Vector vector)
    {
        return new LinFloat64VectorComposer().SetVector(vector);
    }


    private Dictionary<int, double> _indexScalarDictionary
        = new Dictionary<int, double>();

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => _indexScalarDictionary.Count == 0
            ? 0
            : _indexScalarDictionary.Max(p => p.Key) + 1;

    /// <summary>
    /// Gets a value indicating whether this object is zero.
    /// </summary>
    public bool IsZero
        => _indexScalarDictionary.Count == 0;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public double this[int index]
    {
        get => GetTermScalarValue(index);
        set => SetTerm(index, value);
    }

    /// <summary>
    /// Gets the index scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<int, double>> IndexScalarPairs
        => _indexScalarDictionary;

    /// <summary>
    /// Gets the basis blade scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<LinBasisVector, double>> BasisBladeScalarPairs
        => _indexScalarDictionary.Select(p =>
            new KeyValuePair<LinBasisVector, double>(
                p.Key.ToLinBasisVector(),
                p.Value
            )
        );


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorComposer()
    {
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _indexScalarDictionary.IsValidLinVectorDictionary();
    }

    /// <summary>
    /// Clears the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer Clear()
    {
        _indexScalarDictionary.Clear();

        return this;
    }

    /// <summary>
    /// Clears the term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer ClearTerm(int index)
    {
        _indexScalarDictionary.Remove(index);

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
        return _indexScalarDictionary.GetValueOrDefault(basisBlade, 0d);
    }

    /// <summary>
    /// Removes the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer RemoveTerm(int basisBlade)
    {
        _indexScalarDictionary.Remove(basisBlade);

        return this;
    }


    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetTerm(int basisBlade, double scalar)
    {
        if (basisBlade < 0)
            throw new ArgumentOutOfRangeException(
                nameof(basisBlade),
                "Basis vector indices must be non-negative"
            );

        if (double.IsNaN(scalar))
            throw new ArgumentException(
                "NaN scalars are not allowed in a vector",
                nameof(scalar)
            );

        if (scalar.IsZero())
            _indexScalarDictionary.Remove(basisBlade);
        else
            _indexScalarDictionary.AddOrSet(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetVector(RealVector vector)
    {
        foreach (var (basis, scalar) in vector.EnumerateIndexed())
            SetTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetVector(LinFloat64Vector vector)
    {
        foreach (var (basis, scalar) in vector.IndexScalarPairs)
            SetTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Sets the vector negative.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetVectorNegative(LinFloat64Vector vector)
    {
        foreach (var (basis, scalar) in vector.IndexScalarPairs)
            SetTerm(basis, -scalar);

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetVector(LinBasisVector vector, double scalingFactor)
    {
        var index = vector.Index;
        var sign = vector.Sign;

        if (sign.IsPositive)
            SetTerm(index, scalingFactor);

        else if (sign.IsNegative)
            SetTerm(index, -scalingFactor);

        else
            RemoveTerm(index);

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetVector(LinFloat64Vector vector, double scalingFactor)
    {
        foreach (var (basis, scalar) in vector.IndexScalarPairs)
            SetTerm(basis, scalar * scalingFactor);

        return this;
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerm(int basisBlade, double scalar)
    {
        if (basisBlade < 0)
            throw new ArgumentOutOfRangeException(
                nameof(basisBlade),
                "Basis vector indices must be non-negative"
            );

        if (double.IsNaN(scalar))
            throw new ArgumentException(
                "NaN scalars are not allowed in a vector",
                nameof(scalar)
            );

        if (scalar.IsZero())
            return this;

        if (_indexScalarDictionary.TryGetValue(basisBlade, out var scalar1))
        {
            var scalar2 = scalar1 + scalar;

            // Inf - Inf is the only way two non-NaN scalars can sum to NaN
            if (double.IsNaN(scalar2))
                throw new ArgumentException(
                    "NaN scalars are not allowed in a vector",
                    nameof(scalar)
                );

            if (scalar2.IsZero())
                _indexScalarDictionary.Remove(basisBlade);
            else
                _indexScalarDictionary[basisBlade] = scalar2;
        }
        else
            _indexScalarDictionary.Add(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerms(IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (basisBlade, scalar) in termList)
            AddTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddVector(LinFloat64Vector vector)
    {
        foreach (var (basisBlade, scalar) in vector.IndexScalarPairs)
            AddTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddVector(LinBasisVector vector)
    {
        var index = vector.Index;
        var sign = vector.Sign;

        if (sign.IsPositive)
            AddTerm(index, 1);

        else if (sign.IsNegative)
            AddTerm(index, -1);

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddVector(LinBasisVector vector, double scalingFactor)
    {
        var index = vector.Index;
        var sign = vector.Sign;

        if (sign.IsPositive)
            AddTerm(index, scalingFactor);

        else if (sign.IsNegative)
            AddTerm(index, -scalingFactor);

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddVector(LinFloat64Vector vector, double scalingFactor)
    {
        foreach (var (basisBlade, scalar) in vector.IndexScalarPairs)
            AddTerm(
                basisBlade,
                scalar * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerm(int basisBlade, double scalar)
    {
        if (basisBlade < 0)
            throw new ArgumentOutOfRangeException(
                nameof(basisBlade),
                "Basis vector indices must be non-negative"
            );

        if (double.IsNaN(scalar))
            throw new ArgumentException(
                "NaN scalars are not allowed in a vector",
                nameof(scalar)
            );

        if (scalar.IsZero())
            return this;

        if (_indexScalarDictionary.TryGetValue(basisBlade, out var scalar1))
        {
            var scalar2 = scalar1 - scalar;

            // Inf - Inf is the only way two non-NaN scalars can produce NaN
            if (double.IsNaN(scalar2))
                throw new ArgumentException(
                    "NaN scalars are not allowed in a vector",
                    nameof(scalar)
                );

            if (scalar2.IsZero())
                _indexScalarDictionary.Remove(basisBlade);
            else
                _indexScalarDictionary[basisBlade] = scalar2;
        }
        else
            _indexScalarDictionary.Add(basisBlade, -scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerms(IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (basisBlade, scalar) in termList)
            SubtractTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractVector(LinBasisVector vector)
    {
        var index = vector.Index;
        var sign = vector.Sign;

        if (sign.IsPositive)
            AddTerm(index, -1);

        else if (sign.IsNegative)
            AddTerm(index, 1);

        return this;
    }

    /// <summary>
    /// Subtracts the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractVector(LinFloat64Vector vector)
    {
        foreach (var (basisBlade, scalar) in vector.IndexScalarPairs)
            SubtractTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractVector(LinFloat64Vector vector, double scalingFactor)
    {
        foreach (var (basisBlade, scalar) in vector.IndexScalarPairs)
            SubtractTerm(
                basisBlade,
                scalar * scalingFactor
            );

        return this;
    }


    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetTerm(LinBasisVector basisBlade)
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
    /// Sets the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetTerm(LinBasisVector basisBlade, double scalar)
    {
        if (basisBlade.IsZero || scalar.IsZero())
            return RemoveTerm(basisBlade.Index);

        var scalar1 = basisBlade.IsPositive
            ? scalar
            : -scalar;

        return SetTerm(
            basisBlade.Index,
            scalar1
        );
    }

    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetTerm(LinFloat64VectorTerm term)
    {
        return SetTerm(term.Index, term.ScalarValue);
    }

    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetTerm(LinFloat64VectorTerm term, IntegerSign scalar)
    {
        if (scalar.IsZero || term.IsZero)
            return RemoveTerm(term.Index);

        var scalar1 = scalar.IsPositive
            ? term.ScalarValue
            : -term.ScalarValue;

        return SetTerm(term.Index, scalar1);
    }

    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetTerm(LinFloat64VectorTerm term, double scalar)
    {
        var scalar1 = term.ScalarValue * scalar;

        return SetTerm(term.Index, scalar1);
    }

    /// <summary>
    /// Sets the term negative.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SetTermNegative(LinFloat64VectorTerm term)
    {
        return SetTerm(
            term.Index,
            -term.ScalarValue
        );
    }

    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetTerms(IEnumerable<double> termList)
    {
        var index = 0;
        foreach (var scalar in termList)
            SetTerm(index++, scalar);

        return this;
    }

    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetTerms(IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            SetTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetTerms(IEnumerable<KeyValuePair<LinBasisVector, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            SetTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SetTerms(IEnumerable<LinFloat64VectorTerm> termList)
    {
        foreach (var (basis, scalar) in termList)
            SetTerm(basis.Index, scalar);

        return this;
    }


    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerm(int basisBlade, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (scalar.IsZero())
            return this;

        return AddTerm(
            basisBlade,
            scalar
        );
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerm(LinBasisVector basisBlade)
    {
        if (basisBlade.IsZero)
            return this;

        var scalar = basisBlade.IsPositive
            ? 1d : -1d;

        return AddTerm(
            basisBlade.Index,
            scalar
        );
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerm(LinBasisVector basisBlade, double scalar)
    {
        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        var scalar1 = basisBlade.IsPositive
            ? scalar
            : -scalar;

        return AddTerm(
            basisBlade.Index,
            scalar1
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
    public LinFloat64VectorComposer AddTerm(LinBasisVector basisBlade, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        return AddTerm(
            basisBlade.Index,
            basisBlade.IsPositive ? scalar : -scalar
        );
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerm(LinFloat64VectorTerm term)
    {
        if (term.IsZero)
            return this;

        return AddTerm(term.Index, term.ScalarValue);
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerm(LinFloat64VectorTerm term, int scalar)
    {
        if (scalar == 0 || term.IsZero)
            return this;

        var scalar1 = scalar == 1
            ? term.ScalarValue
            : term.ScalarValue * scalar;

        return AddTerm(
            term.Index,
            scalar1
        );
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTerm(LinFloat64VectorTerm term, double scalar)
    {
        var scalar1 = term.ScalarValue * scalar;

        return scalar1.IsZero()
            ? this
            : AddTerm(term.Index, scalar1);
    }

    /// <summary>
    /// Adds the term negative.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer AddTermNegative(LinFloat64VectorTerm term)
    {
        return term.IsZero
            ? this
            : AddTerm(term.Index, -term.ScalarValue);
    }

    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer AddTerms(IEnumerable<KeyValuePair<LinBasisVector, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            AddTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer AddTerms(IEnumerable<LinFloat64VectorTerm> termList)
    {
        foreach (var (basis, scalar) in termList)
            AddTerm(basis.Index, scalar);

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
    public LinFloat64VectorComposer SubtractTerm(int basisBlade, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (scalar.IsZero())
            return this;

        return SubtractTerm(
            basisBlade,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerm(LinBasisVector basisBlade)
    {
        if (basisBlade.IsZero)
            return this;

        var scalar = basisBlade.IsPositive
            ? 1d
            : -1d;

        return SubtractTerm(
            basisBlade.Index,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerm(LinBasisVector basisBlade, double scalar)
    {
        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        var scalar1 = basisBlade.IsPositive
            ? scalar : -scalar;

        return SubtractTerm(basisBlade.Index, scalar1);
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerm(LinBasisVector basisBlade, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        if (basisBlade.IsNegative)
            scalar = -scalar;

        return SubtractTerm(basisBlade.Index, scalar);
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerm(LinFloat64VectorTerm term)
    {
        return term.IsZero
            ? this
            : SubtractTerm(term.Index, term.ScalarValue);
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerm(LinFloat64VectorTerm term, int scalar)
    {
        if (scalar == 0 || term.IsZero)
            return this;

        var scalar1 = term.ScalarValue * scalar;

        return SubtractTerm(term.Index, scalar1);
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTerm(LinFloat64VectorTerm term, double scalar)
    {
        var scalar1 = term.ScalarValue * scalar;

        return scalar1.IsZero()
            ? this
            : SubtractTerm(term.Index, scalar1);
    }

    /// <summary>
    /// Subtracts the term negative.
    /// </summary>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer SubtractTermNegative(LinFloat64VectorTerm term)
    {
        if (term.IsZero)
            return this;

        return SubtractTerm(
            term.Index,
            -term.ScalarValue
        );
    }

    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SubtractTerms(IEnumerable<KeyValuePair<LinBasisVector, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            SubtractTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer SubtractTerms(IEnumerable<LinFloat64VectorTerm> termList)
    {
        foreach (var (basis, scalar) in termList)
            SubtractTerm(basis.Index, scalar);

        return this;
    }


    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer MapScalars(Func<double, double> mappingFunction)
    {
        if (_indexScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<int, double>();

        foreach (var (id, scalar) in _indexScalarDictionary)
        {
            var scalar1 = mappingFunction(scalar);

            if (!scalar1.IsValid())
                throw new InvalidOperationException(
                    "NaN scalars are not allowed in a vector"
                );

            if (!scalar1.IsZero())
                idScalarDictionary.Add(id, scalar1);
        }

        _indexScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer MapScalars(Func<int, double, double> mappingFunction)
    {
        if (_indexScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<int, double>();

        foreach (var (id, scalar) in _indexScalarDictionary)
        {
            var scalar1 = mappingFunction(id, scalar);

            if (!scalar1.IsValid())
                throw new InvalidOperationException(
                    "NaN scalars are not allowed in a vector"
                );

            if (!scalar1.IsZero())
                idScalarDictionary.Add(id, scalar1);
        }

        _indexScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer MapBasisVectors(Func<int, int> mappingFunction)
    {
        if (_indexScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<int, double>();

        foreach (var (id, scalar) in _indexScalarDictionary)
        {
            var id1 = mappingFunction(id);

            if (idScalarDictionary.TryGetValue(id1, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException(
                        "NaN scalars are not allowed in a vector"
                    );

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(id1);
                else
                    idScalarDictionary[id1] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(id1, scalar);
            }
        }

        _indexScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer MapBasisVectors(Func<int, double, int> mappingFunction)
    {
        if (_indexScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<int, double>();

        foreach (var (id, scalar) in _indexScalarDictionary)
        {
            var id1 = mappingFunction(id, scalar);

            if (idScalarDictionary.TryGetValue(id1, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException(
                        "NaN scalars are not allowed in a vector"
                    );

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(id1);
                else
                    idScalarDictionary[id1] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(id1, scalar);
            }
        }

        _indexScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the terms.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer MapTerms(Func<int, double, KeyValuePair<int, double>> mappingFunction)
    {
        if (_indexScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<int, double>();

        foreach (var (id, scalar) in _indexScalarDictionary)
        {
            var term1 = mappingFunction(id, scalar);

            if (term1.Value.IsZero())
                continue;

            if (idScalarDictionary.TryGetValue(term1.Key, out var scalar2))
            {
                var scalar1 = scalar2 + term1.Value;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException(
                        "NaN scalars are not allowed in a vector"
                    );

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(term1.Key);
                else
                    idScalarDictionary[term1.Key] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(term1.Key, term1.Value);
            }
        }

        _indexScalarDictionary = idScalarDictionary;

        return this;
    }


    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer Negative()
    {
        return MapScalars(s => -s);
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer Times(double scalarFactor)
    {
        return MapScalars(s => s * scalarFactor);
    }

    /// <summary>
    /// Divides the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorComposer Divide(double scalarFactor)
    {
        // Divide each scalar directly: multiplying by a pre-computed reciprocal
        // 1 / scalarFactor would round twice and overflow for very small factors
        return MapScalars(s => s / scalarFactor);
    }

    /// <summary>
    /// Computes the squared Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    public double ENormSquared()
    {
        var sum = 0d;

        foreach (var scalar in _indexScalarDictionary.Values)
            sum += scalar * scalar;

        return sum;
    }

    /// <summary>
    /// Computes the Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ENorm()
    {
        return _indexScalarDictionary.Values.L2NormRobust();
    }

    /// <summary>
    /// Computes the dot product of the vectors.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public double VectorDot(IReadOnlyList<double> vector)
    {
        var count = vector.Count;

        var dot = 0d;
        foreach (var (index, scalar) in _indexScalarDictionary)
        {
            // Terms beyond the end of the given vector contribute nothing
            if ((uint)index < (uint)count)
                dot += scalar * vector[index];
        }

        return dot;
    }

    /// <summary>
    /// Computes the dot product of the vectors.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public double VectorDot(IReadOnlyDictionary<int, double> vector)
    {
        var dot = 0d;

        // Iterate the dictionary with fewer terms and probe the other one
        if (_indexScalarDictionary.Count <= vector.Count)
        {
            foreach (var (index, scalar1) in _indexScalarDictionary)
            {
                if (vector.TryGetValue(index, out var scalar2))
                    dot += scalar1 * scalar2;
            }
        }
        else
        {
            foreach (var (index, scalar2) in vector)
            {
                if (_indexScalarDictionary.TryGetValue(index, out var scalar1))
                    dot += scalar1 * scalar2;
            }
        }

        return dot;
    }


    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetLinVector()
    {
        // Hand the dictionary over to the immutable vector and start a new one, so
        // that later changes to this composer never modify the returned vector.
        // Indices and scalars of every term were already validated when added.
        var indexScalarDictionary = _indexScalarDictionary;
        _indexScalarDictionary = new Dictionary<int, double>();

        return LinFloat64Vector.Create(indexScalarDictionary);
    }

    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public RealVector GetMathNetVector()
    {
        // Hand the dictionary over to the immutable vector and start a new one, so
        // that later changes to this composer never modify the returned vector.
        // Indices and scalars of every term were already validated when added.
        var indexScalarDictionary = _indexScalarDictionary;
        _indexScalarDictionary = new Dictionary<int, double>();

        return indexScalarDictionary.ToMathNetDenseVector();
    }

}

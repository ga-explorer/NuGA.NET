using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;

namespace NuGA.NET.LinearAlgebra.Vectors.SpaceND;

/// <summary>
/// Represents a vector term.
/// </summary>
public sealed record LinFloat64VectorTerm :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm operator +(LinFloat64VectorTerm b1)
    {
        return b1;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm operator -(LinFloat64VectorTerm b1)
    {
        return new LinFloat64VectorTerm(b1.BasisVector, -b1.Scalar);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <param name="b2">The second b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm operator +(LinFloat64VectorTerm b1, LinFloat64VectorTerm b2)
    {
        if (!b1.BasisVector.Equals(b2.BasisVector))
            throw new InvalidOperationException();

        return new LinFloat64VectorTerm(b1.BasisVector, b1.Scalar + b2.Scalar);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <param name="b2">The second b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm operator -(LinFloat64VectorTerm b1, LinFloat64VectorTerm b2)
    {
        if (!b1.BasisVector.Equals(b2.BasisVector))
            throw new InvalidOperationException();

        return new LinFloat64VectorTerm(b1.BasisVector, b1.Scalar - b2.Scalar);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <param name="s2">The second scalar.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm operator *(LinFloat64VectorTerm b1, double s2)
    {
        return new LinFloat64VectorTerm(b1.BasisVector, b1.Scalar * s2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first scalar.</param>
    /// <param name="b2">The second b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm operator *(double s1, LinFloat64VectorTerm b2)
    {
        return new LinFloat64VectorTerm(b2.BasisVector, s1 * b2.Scalar);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <param name="s2">The second scalar.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm operator /(LinFloat64VectorTerm b1, double s2)
    {
        return new LinFloat64VectorTerm(b1.BasisVector, b1.Scalar / s2);
    }


    /// <summary>
    /// Gets the basis vector.
    /// </summary>
    public LinBasisVector BasisVector { get; }

    /// <summary>
    /// Gets the index.
    /// </summary>
    public int Index
        => BasisVector.Index;

    private double _scalar;
    /// <summary>
    /// Gets the scalar.
    /// </summary>
    public double Scalar
    {
        get => _scalar;
        private set
        {
            if (!value.IsValid())
                throw new ArgumentException(
                    "NaN scalars are not allowed in a vector term",
                    nameof(value)
                );

            _scalar = value;
        }
    }

    /// <summary>
    /// Gets the scalar value.
    /// </summary>
    public double ScalarValue
        => Scalar;

    /// <summary>
    /// Gets a value indicating whether this object is negative.
    /// </summary>
    public bool IsNegative
        => Scalar < 0;

    /// <summary>
    /// Gets a value indicating whether this object is zero.
    /// </summary>
    public bool IsZero
        => Scalar == 0;

    /// <summary>
    /// Gets a value indicating whether this object is positive.
    /// </summary>
    public bool IsPositive
        => Scalar > 0;

    /// <summary>
    /// Gets a value indicating whether this object is non zero.
    /// </summary>
    public bool IsNonZero
        => Scalar != 0;

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => BasisVector.VSpaceDimensions;


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64VectorTerm"/> type.
    /// </summary>
    /// <param name="basisVector">The basis vector.</param>
    /// <param name="scalar">The scalar.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64VectorTerm(LinBasisVector basisVector, double scalar)
    {
        Debug.Assert(basisVector.IsValid() && scalar.IsValid());

        if (basisVector.IsPositive)
        {
            BasisVector = basisVector;
            _scalar = scalar;
        }
        else
        {
            BasisVector = basisVector.Negative();
            _scalar = -scalar;
        }
    }


    /// <summary>
    /// Splits this object into its components.
    /// </summary>
    /// <param name="basisVector">The basis vector.</param>
    /// <param name="scalar">The scalar.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out LinBasisVector basisVector, out double scalar)
    {
        basisVector = BasisVector;
        scalar = Scalar;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return BasisVector.IsValid() &&
               ScalarValue.IsValid();
    }

    /// <summary>
    /// Gets the vector index scalar record.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<int, double> GetVectorIndexScalarRecord()
    {
        return new Tuple<int, double>(
            BasisVector.Index,
            ScalarValue
        );
    }

    /// <summary>
    /// Sets the scalar.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm SetScalar(double scalar)
    {
        Scalar = scalar;

        return this;
    }



    /// <summary>
    /// Gets the copy.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm GetCopy()
    {
        return new LinFloat64VectorTerm(BasisVector, Scalar);
    }

    /// <summary>
    /// Gets the scaled copy.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm GetScaledCopy(int scalarFactor)
    {
        return new LinFloat64VectorTerm(
            BasisVector,
            Scalar * scalarFactor
        );
    }

    /// <summary>
    /// Gets the scaled copy.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm GetScaledCopy(double scalarFactor)
    {
        return new LinFloat64VectorTerm(
            BasisVector,
            Scalar * scalarFactor
        );
    }


    /// <summary>
    /// Computes the in place negative.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm InPlaceNegative()
    {
        Scalar = -Scalar;

        return this;
    }

    /// <summary>
    /// Computes the in place times.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm InPlaceTimes(int scalarFactor)
    {
        Scalar *= scalarFactor;

        return this;
    }

    /// <summary>
    /// Computes the in place times.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm InPlaceTimes(double scalarFactor)
    {
        Scalar *= scalarFactor;

        return this;
    }


    /// <summary>
    /// Computes the Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ENorm()
    {
        return Scalar.Abs();
    }

    /// <summary>
    /// Computes the squared Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ENormSquared()
    {
        return Scalar * Scalar;
    }

    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm Negative()
    {
        return new LinFloat64VectorTerm(
            BasisVector,
            -Scalar
        );
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm Times(int scalarFactor)
    {
        return new LinFloat64VectorTerm(
            BasisVector,
            Scalar * scalarFactor
        );
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm Times(double scalarFactor)
    {
        return new LinFloat64VectorTerm(
            BasisVector,
            Scalar * scalarFactor
        );
    }

    /// <summary>
    /// Computes the Euclidean inverse, the term divided by the squared norm of its
    /// vector, which for the single term (s)·eᵢ is exactly (1/s)·eᵢ. A zero term
    /// has no inverse and maps to itself, like the zero vector does in
    /// <see cref="LinFloat64Vector.VectorEInverse"/>.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm EInverse()
    {
        // 1 / Scalar is the mathematically exact result with a single rounding;
        // the previous s * (1 / (s * s)) rounded twice and underflowed the
        // squared scalar to zero for very small scalars
        return IsZero
            ? GetCopy()
            : new LinFloat64VectorTerm(BasisVector, 1d / Scalar);
    }


    /// <summary>
    /// Computes the Euclidean scalar product.
    /// </summary>
    /// <param name="term2">The second term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ESp(LinFloat64VectorTerm term2)
    {
        return BasisVector.Index == term2.Index
            ? Scalar * term2.Scalar
            : 0d;
    }

    
    /// <summary>
    /// Converts this object to a linear vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ToLinVector()
    {
        if (IsZero)
            return LinFloat64Vector.Zero;

        var basisScalarDictionary =
            new SingleItemDictionary<int, double>(Index, ScalarValue);

        return LinFloat64Vector.Create(basisScalarDictionary);
    }


    /// <summary>
    /// Determines whether this object equals the given one.
    /// </summary>
    /// <param name="other">The other.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Equals(LinFloat64VectorTerm? other)
    {
        if (ReferenceEquals(null, other)) return false;
        if (ReferenceEquals(this, other)) return true;

        return Equals(Scalar, other.Scalar) &&
               Equals(BasisVector, other.BasisVector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetHashCode()
    {
        return HashCode.Combine(Scalar, BasisVector);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({Scalar}){BasisVector}";
    }

}
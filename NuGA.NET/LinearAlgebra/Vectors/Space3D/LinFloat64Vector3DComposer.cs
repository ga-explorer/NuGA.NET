using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// A mutable builder that accumulates terms and produces a vector 3-D.
/// </summary>
public sealed class LinFloat64Vector3DComposer :
    ILinFloat64Vector3D
{
    /// <summary>
    /// Creates a vector 3-D composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3DComposer Create()
    {
        return new LinFloat64Vector3DComposer();
    }

    /// <summary>
    /// Creates a vector 3-D composer.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3DComposer Create(double x, double y, double z)
    {
        return new LinFloat64Vector3DComposer(x, y, z);
    }

    /// <summary>
    /// Creates a vector 3-D composer.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3DComposer Create(ITriplet<double> vector)
    {
        return new LinFloat64Vector3DComposer(
            vector.Item1,
            vector.Item2,
            vector.Item3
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
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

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


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector3DComposer()
    {
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector3DComposer(double x, double y, double z)
    {
        X = x;
        Y = y;
        Z = z;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return X.IsValid() && Y.IsValid() && Z.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return X.IsZero() && Y.IsZero() && Z.IsZero();
    }

    /// <summary>
    /// Clears the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer Clear()
    {
        X = Float64Scalar.Zero;
        Y = Float64Scalar.Zero;
        Z = Float64Scalar.Zero;

        return this;
    }

    /// <summary>
    /// Clears the term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer ClearTerm(int index)
    {
        if (index == 0)
            X = Float64Scalar.Zero;
        else if (index == 1)
            Y = Float64Scalar.Zero;
        else if (index == 2)
            Z = Float64Scalar.Zero;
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
            _ => 0
        };
    }

    /// <summary>
    /// Removes the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer RemoveTerm(int basisBlade)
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
    public LinFloat64Vector3DComposer SetTerm(int basisBlade, double scalar)
    {
        this[basisBlade] = scalar;

        return this;
    }

    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer SetTerm(LinBasisVector axis)
    {
        if (axis == LinBasisVector.Px)
            X = 1;

        else if (axis == LinBasisVector.Py)
            Y = 1;

        else if (axis == LinBasisVector.Pz)
            Z = 1;

        else if (axis == LinBasisVector.Nx)
            X = -1;

        else if (axis == LinBasisVector.Ny)
            Y = -1;

        else if (axis == LinBasisVector.Nz)
            Z = -1;

        else
            throw new ArgumentOutOfRangeException(nameof(axis));

        return this;
    }

    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer SetTerm(LinBasisVector axis, double scalar)
    {
        if (axis == LinBasisVector.Px)
            X = scalar;

        else if (axis == LinBasisVector.Py)
            Y = scalar;

        else if (axis == LinBasisVector.Pz)
            Z = scalar;

        else if (axis == LinBasisVector.Nx)
            X = -scalar;

        else if (axis == LinBasisVector.Ny)
            Y = -scalar;

        else if (axis == LinBasisVector.Nz)
            Z = -scalar;
        
        else
            throw new ArgumentOutOfRangeException(nameof(axis));

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3DComposer SetVector(double x, double y, double z)
    {
        X = x;
        Y = y;
        Z = z;

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3DComposer SetVector(ITriplet<double> vector)
    {
        X = vector.Item1;
        Y = vector.Item2;
        Z = vector.Item3;

        return this;
    }

    /// <summary>
    /// Sets the vector negative.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3DComposer SetVectorNegative(ITriplet<double> vector)
    {
        X = -vector.Item1;
        Y = -vector.Item2;
        Z = -vector.Item3;

        return this;
    }

    /// <summary>
    /// Sets the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3DComposer SetVector(ITriplet<double> vector, double scalingFactor)
    {
        X = scalingFactor * vector.Item1;
        Y = scalingFactor * vector.Item2;
        Z = scalingFactor * vector.Item3;

        return this;
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer AddTerm(int basisBlade, double scalar)
    {
        this[basisBlade] += scalar;

        return this;
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer AddTerm(LinBasisVector axis)
    {
        if (axis == LinBasisVector.Px)
            X += 1;

        else if (axis == LinBasisVector.Py)
            Y += 1;

        else if (axis == LinBasisVector.Pz)
            Z += 1;

        else if (axis == LinBasisVector.Nx)
            X -= 1;

        else if (axis == LinBasisVector.Ny)
            Y -= 1;

        else if (axis == LinBasisVector.Nz)
            Z -= 1;
        
        else
            throw new ArgumentOutOfRangeException(nameof(axis));

        return this;
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer AddTerm(LinBasisVector axis, double scalar)
    {
        if (axis == LinBasisVector.Px)
            X += scalar;

        else if (axis == LinBasisVector.Py)
            Y += scalar;

        else if (axis == LinBasisVector.Pz)
            Z += scalar;

        else if (axis == LinBasisVector.Nx)
            X -= scalar;

        else if (axis == LinBasisVector.Ny)
            Y -= scalar;

        else if (axis == LinBasisVector.Nz)
            Z -= scalar;
        
        else
            throw new ArgumentOutOfRangeException(nameof(axis));

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer AddVector(ITriplet<double> vector)
    {
        X += vector.Item1;
        Y += vector.Item2;
        Z += vector.Item3;

        return this;
    }

    /// <summary>
    /// Adds the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer AddVector(ITriplet<double> vector, double scalingFactor)
    {
        X += scalingFactor * vector.Item1;
        Y += scalingFactor * vector.Item2;
        Z += scalingFactor * vector.Item3;

        return this;
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer SubtractTerm(int basisBlade, double scalar)
    {
        this[basisBlade] -= scalar;

        return this;
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer SubtractTerm(LinBasisVector axis)
    {
        if (axis == LinBasisVector.Px)
            X -= 1;

        else if (axis == LinBasisVector.Py)
            Y -= 1;

        else if (axis == LinBasisVector.Pz)
            Z -= 1;

        else if (axis == LinBasisVector.Nx)
            X += 1;

        else if (axis == LinBasisVector.Ny)
            Y += 1;

        else if (axis == LinBasisVector.Nz)
            Z += 1;
        
        else 
            throw new ArgumentOutOfRangeException(nameof(axis));

        return this;
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer SubtractTerm(LinBasisVector axis, double scalar)
    {
        if (axis == LinBasisVector.Px)
            X -= scalar;

        else if (axis == LinBasisVector.Py)
            Y -= scalar;

        else if (axis == LinBasisVector.Pz)
            Z -= scalar;

        else if (axis == LinBasisVector.Nx)
            X += scalar;

        else if (axis == LinBasisVector.Ny)
            Y += scalar;

        else if (axis == LinBasisVector.Nz)
            Z += scalar;
        
        else 
            throw new ArgumentOutOfRangeException(nameof(axis));

        return this;
    }

    /// <summary>
    /// Subtracts the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer SubtractVector(ITriplet<double> vector)
    {
        X -= vector.Item1;
        Y -= vector.Item2;
        Z -= vector.Item3;

        return this;
    }

    /// <summary>
    /// Subtracts the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer SubtractVector(ITriplet<double> vector, double scalingFactor)
    {
        X -= scalingFactor * vector.Item1;
        Y -= scalingFactor * vector.Item2;
        Z -= scalingFactor * vector.Item3;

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
    public LinFloat64Vector3DComposer AddTerm(int basisBlade, double scalar1, double scalar2)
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
    public LinFloat64Vector3DComposer SubtractTerm(int basisBlade, double scalar1, double scalar2)
    {
        this[basisBlade] -= scalar1 * scalar2;

        return this;
    }


    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3DComposer MapScalars(Func<double, double> mappingFunction)
    {
        X = mappingFunction(X);
        Y = mappingFunction(Y);
        Z = mappingFunction(Z);

        return this;
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3DComposer MapScalars(Func<int, double, double> mappingFunction)
    {
        X = mappingFunction(0, X);
        Y = mappingFunction(1, Y);
        Z = mappingFunction(2, Z);

        return this;
    }


    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer Negative()
    {
        X = -X;
        Y = -Y;
        Z = -Z;

        return this;
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer Times(double scalarFactor)
    {
        X *= scalarFactor;
        Y *= scalarFactor;
        Z *= scalarFactor;

        return this;
    }

    /// <summary>
    /// Divides the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer Divide(double scalarFactor)
    {
        scalarFactor = 1d / scalarFactor;

        X *= scalarFactor;
        Y *= scalarFactor;
        Z *= scalarFactor;

        return this;
    }

    /// <summary>
    /// Divides this object by e norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3DComposer DivideByENorm()
    {
        var scalarFactor = 1d / ENorm();

        X *= scalarFactor;
        Y *= scalarFactor;
        Z *= scalarFactor;

        return this;
    }

    /// <summary>
    /// Computes the squared Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ENormSquared()
    {
        return X * X + Y * Y + Z * Z;
    }

    /// <summary>
    /// Computes the Euclidean norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ENorm()
    {
        return Float64Utils.Hypot(X, Y, Z);
    }


    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetVector()
    {
        return LinFloat64Vector3D.Create(X, Y, Z);
    }

}
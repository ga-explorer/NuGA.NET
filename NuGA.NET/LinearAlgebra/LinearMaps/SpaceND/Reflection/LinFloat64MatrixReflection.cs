using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Reflection;

/// <summary>
/// Represents a matrix reflection.
/// </summary>
public sealed class LinFloat64MatrixReflection :
    LinFloat64ReflectionBase
{
    /// <summary>
    /// Creates a matrix reflection from reflection.
    /// </summary>
    /// <param name="reflection">The reflection.</param>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixReflection CreateFromReflection(LinFloat64ReflectionBase reflection, int size)
    {
        var reflectionArray =
            reflection.ToArray(size, size);

        return new LinFloat64MatrixReflection(reflectionArray);
    }

    /// <summary>
    /// Creates a matrix reflection from rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixReflection CreateFromRotation(LinFloat64Rotation rotation, int size)
    {
        var rotationArray =
            rotation.ToArray(size, size);

        return new LinFloat64MatrixReflection(rotationArray);
    }

    /// <summary>
    /// Creates a matrix reflection forward clarke rotation.
    /// </summary>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixReflection CreateForwardClarkeRotation(int size)
    {
        var rotationArray =
            MathNetNumericsMatrixStructureUtils.ClarkeRotationMatrix(size);

        return new LinFloat64MatrixReflection(rotationArray);
    }

    /// <summary>
    /// Creates a matrix reflection inverse clarke rotation.
    /// </summary>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixReflection CreateInverseClarkeRotation(int size)
    {
        var rotationArray =
            MathNetNumericsMatrixStructureUtils.ClarkeRotationMatrix(size).Transpose();

        return new LinFloat64MatrixReflection(rotationArray);
    }


    private readonly Matrix<double> _reflectionMatrix;


    /// <inheritdoc />
    public override int VSpaceDimensions
        => _reflectionMatrix.RowCount;

    /// <inheritdoc />
    public override bool SwapsHandedness
        => _reflectionMatrix.Determinant() < 0;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64MatrixReflection(Matrix<double> rotationArray)
    {
        Debug.Assert(
            rotationArray.Determinant().Abs().IsNearOne()
        );

        _reflectionMatrix = rotationArray;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _reflectionMatrix.Determinant().Abs().IsNearOne();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        return basisIndex < _reflectionMatrix.ColumnCount
            ? _reflectionMatrix.Column(basisIndex).ToVectorNd()
            : LinFloat64Vector.Zero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        return _reflectionMatrix.Multiply(vector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase GetReflectionLinearMapInverse()
    {
        return new LinFloat64MatrixReflection(
            _reflectionMatrix.Transpose()
        );
    }

    /// <inheritdoc />
    public override Matrix<double> ToArray(int rowCount, int colCount)
    {
        var array = new double[rowCount, colCount];

        for (var j = 0; j < rowCount; j++)
            for (var i = 0; i < colCount; i++)
                array[i, j] = _reflectionMatrix[i, j];

        return array.ToMathNetDenseMatrix();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Matrix<double> ToMatrix(int rowCount, int colCount)
    {
        return _reflectionMatrix.SubMatrix(0, rowCount, 0, colCount);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence.CreateFromReflectionMatrix(
            _reflectionMatrix
        );
    }
}
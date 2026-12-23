using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Scaling;

/// <summary>
/// Represents a vector directional scaling sequence 3-D.
/// </summary>
public sealed class LinFloat64VectorDirectionalScalingSequence3D :
    ILinFloat64UnilinearMap3D,
    IReadOnlyList<LinFloat64VectorDirectionalScaling3D>
{
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static VectorDirectionalScalingSequence CreateFromMatrix(Matrix<double> matrix)
    //{
    //    // Make sure it's a square matrix
    //    Debug.Assert(
    //        matrix.RowCount == matrix.ColumnCount
    //    );

    //    var mapList = 
    //        matrix
    //            .GetSimpleEigenSubspaces()
    //            .SelectMany(s => s.GetVectorDirectionalScalingMaps())
    //            //.Select(s => s.ToVectorDirectionalScaling())
    //            .ToList();

    //    return new VectorDirectionalScalingSequence(matrix.RowCount, mapList);
    //}

    /// <summary>
    /// Creates a vector directional scaling sequence 3-D from matrix.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScalingSequence3D CreateFromMatrix(SquareMatrix3 matrix)
    {
        return matrix.GetVectorDirectionalScalingSequence3D();
    }

    /// <summary>
    /// Creates a vector directional scaling sequence 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScalingSequence3D Create()
    {
        return new LinFloat64VectorDirectionalScalingSequence3D();
    }

    /// <summary>
    /// Creates a vector directional scaling sequence 3-D.
    /// </summary>
    /// <param name="scaling">The scaling.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScalingSequence3D Create(LinFloat64VectorDirectionalScaling3D scaling)
    {
        var reflectionSequence =
            new LinFloat64VectorDirectionalScalingSequence3D();

        reflectionSequence.AppendMap(scaling);

        return reflectionSequence;
    }


    private readonly List<LinFloat64VectorDirectionalScaling3D> _mapList
        = [];


    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => _mapList.Count;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public LinFloat64VectorDirectionalScaling3D this[int index]
        => _mapList[index];

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets a value indicating whether this map swaps the handedness (its determinant is negative).
    /// </summary>
    public bool SwapsHandedness
        => _mapList
            .Count(m => m.SwapsHandedness)
            .IsOdd();


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorDirectionalScalingSequence3D()
    {
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorDirectionalScalingSequence3D(int dimensions, List<LinFloat64VectorDirectionalScaling3D> scalingFactorVectorList)
    {
        if (dimensions != 3)
            throw new ArgumentOutOfRangeException(nameof(dimensions));

        _mapList = scalingFactorVectorList;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Appends the map.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingVector">The scaling vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence3D AppendMap(double scalingFactor, LinFloat64Vector3D scalingVector)
    {
        _mapList.Add(
            LinFloat64VectorDirectionalScaling3D.Create(scalingFactor, scalingVector)
        );

        return this;
    }

    /// <summary>
    /// Appends the map.
    /// </summary>
    /// <param name="scaling">The scaling.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence3D AppendMap(LinFloat64VectorDirectionalScaling3D scaling)
    {
        _mapList.Add(scaling);

        return this;
    }

    /// <summary>
    /// Appends the maps.
    /// </summary>
    /// <param name="scalingList">The scaling list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence3D AppendMaps(IEnumerable<LinFloat64VectorDirectionalScaling3D> scalingList)
    {
        foreach (var scaling in scalingList)
            AppendMap(scaling);

        return this;
    }

    /// <summary>
    /// Prepends the map.
    /// </summary>
    /// <param name="scaling">The scaling.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence3D PrependMap(LinFloat64VectorDirectionalScaling3D scaling)
    {
        _mapList.Insert(0, scaling);

        return this;
    }

    /// <summary>
    /// Inserts the map.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="scaling">The scaling.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence3D InsertMap(int index, LinFloat64VectorDirectionalScaling3D scaling)
    {
        _mapList.Insert(index, scaling);

        return this;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _mapList.All(a => a.IsValid());
    }

    /// <summary>
    /// Determines whether this object is the identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsIdentity()
    {
        if (_mapList.Count == 0)
            return true;

        for (var basisIndex = 0; basisIndex < VSpaceDimensions; basisIndex++)
        {
            var isSameVectorBasis =
                MapBasisVector(basisIndex).IsVectorBasis(basisIndex);

            if (!isSameVectorBasis) return false;
        }

        return true;
    }

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        for (var basisIndex = 0; basisIndex < VSpaceDimensions; basisIndex++)
        {
            var isSameVectorBasis =
                MapBasisVector(basisIndex).IsNearVectorBasis(basisIndex, tolerance);

            if (!isSameVectorBasis) return false;
        }

        return true;
    }

    /// <summary>
    /// Maps the vector in place.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public double[] MapVectorInPlace(double[] vector)
    {
        foreach (var scaling in _mapList)
        {
            var u = scaling.ScalingVector;
            var s = (scaling.ScalingFactor - 1d) * vector.VectorDot(u);

            if (s.IsZero()) continue;

            vector[0] += s * u.X;
            vector[1] += s * u.Y;
            vector[2] += s * u.Z;
        }

        return vector;
    }

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        if (_mapList.Count == 0)
            return LinFloat64Vector3D.BasisVectors[basisIndex];

        var composer = LinFloat64Vector3DComposer.Create();

        composer.SetTerm(basisIndex, 1d);

        foreach (var scaling in _mapList)
        {
            var u = scaling.ScalingVector;
            var s = (scaling.ScalingFactor - 1d) * composer.VectorDot(u);

            if (s.IsZero()) continue;

            composer.AddVector(u, s);
        }

        return composer.GetVector();
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        if (_mapList.Count == 0)
            return vector.ToLinVector3D();

        var composer = LinFloat64Vector3DComposer.Create();

        composer.SetVector(vector);

        foreach (var scaling in _mapList)
        {
            var u = scaling.ScalingVector;
            var s = (scaling.ScalingFactor - 1d) * composer.VectorDot(u);

            if (s.IsZero()) continue;

            composer.AddVector(u, s);
        }

        return composer.GetVector();
    }

    /// <summary>
    /// Gets the directional scaling sequence inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence3D GetDirectionalScalingSequenceInverse()
    {
        if (_mapList.Count == 0)
            return this;

        var scalingFactorVectorList =
            ((IEnumerable<LinFloat64VectorDirectionalScaling3D>)_mapList)
            .Reverse()
            .Select(t => t.GetVectorDirectionalScalingInverse())
            .ToList();

        return new LinFloat64VectorDirectionalScalingSequence3D(VSpaceDimensions, scalingFactorVectorList);
    }

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap3D GetInverseMap()
    {
        return GetDirectionalScalingSequenceInverse();
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<LinFloat64VectorDirectionalScaling3D> GetEnumerator()
    {
        return _mapList.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;

/// <summary>
/// Represents a vector directional scaling sequence.
/// </summary>
public sealed class LinFloat64VectorDirectionalScalingSequence :
    ILinFloat64UnilinearMap,
    IReadOnlyList<LinFloat64VectorDirectionalScaling>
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
    /// Creates a vector directional scaling sequence from matrix.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScalingSequence CreateFromMatrix(Matrix<double> matrix)
    {
        return matrix.GetVectorDirectionalScalingSequence();
    }

    /// <summary>
    /// Creates a vector directional scaling sequence.
    /// </summary>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScalingSequence Create(int dimensions)
    {
        return new LinFloat64VectorDirectionalScalingSequence(dimensions);
    }

    /// <summary>
    /// Creates a vector directional scaling sequence.
    /// </summary>
    /// <param name="scaling">The scaling.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScalingSequence Create(LinFloat64VectorDirectionalScaling scaling)
    {
        var reflectionSequence =
            new LinFloat64VectorDirectionalScalingSequence(scaling.VSpaceDimensions);

        reflectionSequence.AppendMap(scaling);

        return reflectionSequence;
    }


    private readonly List<LinFloat64VectorDirectionalScaling> _mapList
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
    public LinFloat64VectorDirectionalScaling this[int index]
        => _mapList[index];

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions { get; }

    /// <summary>
    /// Gets a value indicating whether this map swaps the handedness (its determinant is negative).
    /// </summary>
    public bool SwapsHandedness
        => _mapList
            .Count(m => m.SwapsHandedness)
            .IsOdd();


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorDirectionalScalingSequence(int dimensions)
    {
        if (dimensions < 1)
            throw new ArgumentOutOfRangeException(nameof(dimensions));

        VSpaceDimensions = dimensions;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorDirectionalScalingSequence(int dimensions, List<LinFloat64VectorDirectionalScaling> scalingFactorVectorList)
    {
        if (dimensions < 1)
            throw new ArgumentOutOfRangeException(nameof(dimensions));

        VSpaceDimensions = dimensions;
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
    public LinFloat64VectorDirectionalScalingSequence AppendMap(double scalingFactor, LinFloat64Vector scalingVector)
    {
        _mapList.Add(
            LinFloat64VectorDirectionalScaling.Create(scalingFactor, scalingVector)
        );

        return this;
    }

    /// <summary>
    /// Appends the map.
    /// </summary>
    /// <param name="scaling">The scaling.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence AppendMap(LinFloat64VectorDirectionalScaling scaling)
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
    public LinFloat64VectorDirectionalScalingSequence AppendMaps(IEnumerable<LinFloat64VectorDirectionalScaling> scalingList)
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
    public LinFloat64VectorDirectionalScalingSequence PrependMap(LinFloat64VectorDirectionalScaling scaling)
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
    public LinFloat64VectorDirectionalScalingSequence InsertMap(int index, LinFloat64VectorDirectionalScaling scaling)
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
    /// True if the sequence is an orthogonal map (exact comparison).
    /// </summary>
    public bool IsReflection()
    {
        return IsNearReflection(0d);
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
    /// True if the sequence is an orthogonal map within the tolerance.
    /// </summary>
    public bool IsNearReflection(double tolerance = Float64Utils.DefaultTolerance)
    {
        return LinFloat64UnilinearMapBase.IsNearOrthogonal(this, VSpaceDimensions, tolerance);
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

            foreach (var (i, uScalar) in u)
                vector[i] += s * uScalar;
        }

        return vector;
    }

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        if (_mapList.Count == 0)
            return basisIndex.ToLinVector();

        var composer = LinFloat64VectorComposer.Create();

        composer.SetTerm(basisIndex, 1d);

        foreach (var scaling in _mapList)
        {
            var u = scaling.ScalingVector;
            var s = (scaling.ScalingFactor - 1d) * composer.VectorDot(u);

            if (s.IsZero()) continue;

            composer.AddVector(u, s);
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        if (_mapList.Count == 0)
            return vector;

        var composer = LinFloat64VectorComposer.Create();

        composer.SetVector(vector);

        foreach (var scaling in _mapList)
        {
            var u = scaling.ScalingVector;
            var s = (scaling.ScalingFactor - 1d) * composer.VectorDot(u);

            if (s.IsZero()) continue;

            composer.AddVector(u, s);
        }

        return composer.GetLinVector();
    }

    /// <inheritdoc />
    public IEnumerable<KeyValuePair<int, LinFloat64Vector>> GetMappedBasisVectors(int vSpaceDimensions)
    {
        return LinFloat64UnilinearMapBase.GetMappedBasisVectors(this, vSpaceDimensions);
    }

    /// <summary>
    /// Converts this object to a matrix.
    /// </summary>
    /// <param name="rowCount">The row count.</param>
    /// <param name="colCount">The col count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Matrix<double> ToMatrix(int rowCount, int colCount)
    {
        return LinFloat64UnilinearMapBase.ToMatrix(this, rowCount, colCount);
    }

    /// <inheritdoc />
    public LinFloat64UnilinearMap ToUnilinearMap(int vSpaceDimensions)
    {
        return LinFloat64UnilinearMapBase.ToUnilinearMap(this, vSpaceDimensions);
    }

    /// <inheritdoc />
    public Matrix<double> ToArray(int rowCount, int colCount)
    {
        return LinFloat64UnilinearMapBase.ToMatrix(this, rowCount, colCount);
    }

    /// <summary>
    /// Gets the directional scaling sequence inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScalingSequence GetDirectionalScalingSequenceInverse()
    {
        if (_mapList.Count == 0)
            return this;

        var scalingFactorVectorList =
            ((IEnumerable<LinFloat64VectorDirectionalScaling>)_mapList)
            .Reverse()
            .Select(t => t.GetVectorDirectionalScalingInverse())
            .ToList();

        return new LinFloat64VectorDirectionalScalingSequence(VSpaceDimensions, scalingFactorVectorList);
    }

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap GetInverseMap()
    {
        return GetDirectionalScalingSequenceInverse();
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<LinFloat64VectorDirectionalScaling> GetEnumerator()
    {
        return _mapList.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
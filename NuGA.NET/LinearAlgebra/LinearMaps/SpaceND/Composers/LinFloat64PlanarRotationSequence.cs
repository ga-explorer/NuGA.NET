using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Composers;

/// <summary>
/// Represents a planar rotation sequence.
/// </summary>
public sealed class LinFloat64PlanarRotationSequence :
    LinFloat64Rotation,
    IReadOnlyList<LinFloat64PlanarRotation>
{
    //public static VectorToVectorRotationSequence CreateFromRotationMatrix(Matrix<double> matrix)
    //{
    //    // Make sure it's a rotation matrix
    //    Debug.Assert(
    //        matrix.RowCount == matrix.ColumnCount &&
    //        matrix.Determinant().IsNearOne()
    //    );

    //    var rotationSequence = 
    //        new VectorToVectorRotationSequence(matrix.RowCount);

    //    var eigenPairsCount = MatrixEigenDecomposition(
    //        matrix,
    //        out var realPairs,
    //        out var imagPairs
    //    );

    //    var eigenValueList = new List<System.Numerics.Complex>(eigenPairsCount / 2);
    //    for (var i = 0; i < eigenPairsCount; i++)
    //    {
    //        var realValue = realPairs[i].Item1;
    //        var imagValue = imagPairs[i].Item1;

    //        var realVector = realPairs[i].Item2;
    //        var imagVector = imagPairs[i].Item2;

    //        //Console.WriteLine($"Real Eigen Value {i + 1}: {realValue}");
    //        //Console.WriteLine($"Imag Eigen Value {i + 1}: {imagValue}");
    //        //Console.WriteLine();

    //        //Console.WriteLine($"Real Eigen Vector {i + 1}: {realVector.CreateTuple()}");
    //        //Console.WriteLine($"Imag Eigen Vector {i + 1}: {imagVector.CreateTuple()}");
    //        //Console.WriteLine();

    //        // Ignore identity rotations
    //        if ((realValue - 1d).IsNearZero() && imagValue.IsNearZero())
    //            continue;

    //        // Ignore complex conjugate eigen values (only take first one of the pair)
    //        var conjIndex = eigenValueList.FindIndex(
    //            c => c.IsNearConjugateTo(realValue, imagValue)
    //        );

    //        if (conjIndex >= 0)
    //        {
    //            eigenValueList.RemoveAt(conjIndex);

    //            continue;
    //        }

    //        eigenValueList.Add(
    //            new System.Numerics.Complex(realValue, imagValue)
    //        );

    //        var rotation =
    //            ComplexEigenPairToSimpleVectorRotation(
    //                realValue,
    //                imagValue,
    //                realVector,
    //                imagVector
    //            );

    //        rotationSequence.AppendMap(rotation);
    //    }

    //    return rotationSequence;
    //}

    /// <summary>
    /// Creates a planar rotation sequence from rotation matrix.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotationSequence CreateFromRotationMatrix(Matrix<double> matrix)
    {
        return matrix.GetVectorToVectorRotationSequence();
    }

    /// <summary>
    /// Creates a planar rotation sequence.
    /// </summary>
    /// <param name="dimensions">The dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotationSequence Create(int dimensions)
    {
        return new LinFloat64PlanarRotationSequence(dimensions);
    }

    /// <summary>
    /// Creates a planar rotation sequence.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotationSequence Create(LinFloat64PlanarRotation rotation)
    {
        var rotationSequence =
            new LinFloat64PlanarRotationSequence(rotation.VSpaceDimensions);

        rotationSequence.AppendMap(rotation);

        return rotationSequence;
    }

    /// <summary>
    /// Creates a planar rotation sequence random.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64PlanarRotationSequence CreateRandom(Random random, int dimensions, int count)
    {
        var rotationSequence = new LinFloat64PlanarRotationSequence(dimensions);

        for (var i = 0; i < count; i++)
        {
            var u = random.GetLinVector(dimensions).ToUnitLinVector();
            var v = random.GetLinVector(dimensions).ToUnitLinVector();
            var angle = random.GetPolarAngle();

            rotationSequence.AppendMap(
                LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(u, v, angle)
            );
        }

        return rotationSequence;
    }

    /// <summary>
    /// Creates a planar rotation sequence random orthogonal.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64PlanarRotationSequence CreateRandomOrthogonal(Random random, int dimensions, int count)
    {
        if (count > dimensions / 2)
            throw new ArgumentOutOfRangeException(nameof(count));

        var rotationSequence = new LinFloat64PlanarRotationSequence(dimensions);

        var vectorList =
            random.GetMathNetOrthonormalVectors(dimensions, 2 * count);

        for (var i = 0; i < count; i++)
        {
            var u = vectorList[2 * i].ToLinVector();
            var v = vectorList[2 * i + 1].ToLinVector();
            var angle = random.GetPolarAngle();

            rotationSequence.AppendMap(
                LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(u, v, angle)
            );
        }

        return rotationSequence;
    }


    private readonly List<LinFloat64PlanarRotation> _mapList
        = [];


    /// <inheritdoc />
    public override int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => _mapList.Count;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public LinFloat64PlanarRotation this[int index]
        => _mapList[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PlanarRotationSequence(int dimensions)
    {
        VSpaceDimensions = dimensions;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PlanarRotationSequence(int dimensions, List<LinFloat64PlanarRotation> rotationList)
    {
        VSpaceDimensions = dimensions;
        _mapList = rotationList;
    }


    //private static Triplet<double[]> GetRotationVectorsTriplet(double[] sourceVector, double[] targetVector)
    //{
    //    Debug.Assert(
    //        sourceVector.Length == targetVector.Length &&
    //        sourceVector.GetVectorNormSquared().IsNearOne() &&
    //        targetVector.GetVectorNormSquared().IsNearOne()
    //    );

    //    var angleCos = targetVector.VectorDot(sourceVector).Clamp(-1d, 1d);

    //    Debug.Assert(
    //        !angleCos.IsNearMinusOne()
    //    );

    //    var targetOrthogonalVector = 
    //        targetVector
    //            .VectorSubtract(sourceVector.VectorTimes(angleCos))
    //            .VectorDivideInPlace(1d + angleCos);

    //    return new Triplet<double[]>(
    //        sourceVector,
    //        targetOrthogonalVector,
    //        targetVector
    //    );
    //}

    /// <summary>
    /// Appends the map.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence AppendMap(LinFloat64Vector sourceVector, LinFloat64Vector targetVector)
    {
        _mapList.Add(
            LinFloat64VectorToVectorRotation.CreateFromRotatedVector(sourceVector, targetVector)
        );

        return this;
    }

    /// <summary>
    /// Appends the map.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence AppendMap(LinFloat64Vector sourceVector, LinFloat64Vector targetVector, LinFloat64PolarAngle angle)
    {
        _mapList.Add(
            LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(sourceVector, targetVector, angle)
        );

        return this;
    }

    /// <summary>
    /// Appends the map.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence AppendMap(LinFloat64PlanarRotation rotation)
    {
        if (rotation.VSpaceDimensions != VSpaceDimensions)
            throw new ArgumentException();

        var r2 =
            rotation as LinFloat64VectorToVectorRotation
            ?? LinFloat64VectorToVectorRotation.CreateFromRotatedVector(rotation.BasisVector1, rotation.MapBasisVector1());

        _mapList.Add(r2);

        return this;
    }

    /// <summary>
    /// Prepends the map.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence PrependMap(LinFloat64Vector sourceVector, LinFloat64Vector targetVector)
    {
        _mapList.Insert(
            0,
            LinFloat64VectorToVectorRotation.CreateFromRotatedVector(sourceVector, targetVector)
        );

        return this;
    }

    /// <summary>
    /// Prepends the map.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence PrependMap(LinFloat64PlanarRotation rotation)
    {
        if (rotation.VSpaceDimensions != VSpaceDimensions)
            throw new ArgumentException();

        var r2 =
            rotation as LinFloat64VectorToVectorRotation
            ?? LinFloat64VectorToVectorRotation.CreateFromRotatedVector(rotation.BasisVector1, rotation.MapBasisVector1());

        _mapList.Insert(0, r2);

        return this;
    }

    /// <summary>
    /// Inserts the map.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence InsertMap(int index, LinFloat64Vector sourceVector, LinFloat64Vector targetVector)
    {
        _mapList.Insert(
            index,
            LinFloat64VectorToVectorRotation.CreateFromRotatedVector(sourceVector, targetVector)
        );

        return this;
    }

    /// <summary>
    /// Inserts the map.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence InsertMap(int index, LinFloat64PlanarRotation rotation)
    {
        if (rotation.VSpaceDimensions != VSpaceDimensions)
            throw new ArgumentException();

        var r2 =
            rotation as LinFloat64VectorToVectorRotation
            ?? LinFloat64VectorToVectorRotation.CreateFromRotatedVector(rotation.BasisVector1, rotation.MapBasisVector1());

        _mapList.Insert(index, r2);

        return this;
    }

    /// <summary>
    /// Appends the maps.
    /// </summary>
    /// <param name="rotationList">The rotation list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence AppendMaps(IEnumerable<LinFloat64VectorToVectorRotation> rotationList)
    {
        _mapList.AddRange(rotationList);

        return this;
    }

    /// <summary>
    /// Prepends the maps.
    /// </summary>
    /// <param name="rotationList">The rotation list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence PrependMaps(IEnumerable<LinFloat64VectorToVectorRotation> rotationList)
    {
        _mapList.InsertRange(0, rotationList);

        return this;
    }

    /// <summary>
    /// Inserts the maps.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="rotationList">The rotation list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence InsertMaps(int index, IEnumerable<LinFloat64VectorToVectorRotation> rotationList)
    {
        _mapList.InsertRange(index, rotationList);

        return this;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _mapList.All(r => r.IsValid());
    }

    /// <inheritdoc />
    public override bool IsIdentity()
    {
        for (var basisIndex = 0; basisIndex < VSpaceDimensions; basisIndex++)
        {
            var isSameVectorBasis =
                MapBasisVector(basisIndex).IsVectorBasis(basisIndex);

            if (!isSameVectorBasis) return false;
        }

        return true;
    }

    /// <inheritdoc />
    public override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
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
    /// Test if all rotation planes in this sequence are nearly pair-wise orthogonal
    /// </summary>
    /// <returns>The result.</returns>
    public bool IsNearOrthogonalRotationsSequence(double tolerance = Float64Utils.DefaultTolerance)
    {
        if (_mapList.Count > VSpaceDimensions / 2)
            return false;

        for (var i = 0; i < _mapList.Count; i++)
        {
            var u1 = _mapList[i].BasisVector1;
            var v1 = _mapList[i].MapBasisVector1();

            for (var j = i + 1; j < _mapList.Count; j++)
            {
                var u2 = _mapList[j].BasisVector1;
                var v2 = _mapList[j].MapBasisVector1();

                if (!u1.IsNearOrthogonalTo(u2, tolerance)) return false;
                if (!u1.IsNearOrthogonalTo(v2, tolerance)) return false;
                if (!v1.IsNearOrthogonalTo(u2, tolerance)) return false;
                if (!v1.IsNearOrthogonalTo(v2, tolerance)) return false;
            }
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
        foreach (var rotation in _mapList)
        {
            var u1 = rotation.BasisVector1;
            var u2 = rotation.BasisVector2;

            // Components of the vector inside the rotation plane
            var s = vector.VectorDot(u1);
            var r = vector.VectorDot(u2);

            // Rotated in-plane components (same formula as MapVectorProjection)
            var u1Scalar = rotation.RotationAngleCos * s - rotation.RotationAngleSin * r;
            var u2Scalar = rotation.RotationAngleCos * r + rotation.RotationAngleSin * s;

            var d1 = u1Scalar - s;
            var d2 = u2Scalar - r;

            if (d1.IsZero() && d2.IsZero())
                continue;

            for (var i = 0; i < VSpaceDimensions; i++)
                vector[i] += d1 * u1[i] + d2 * u2[i];
        }

        return vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        return MapVector(basisIndex.ToLinVector());
    }

    /// <summary>
    /// Applies the rotations of the sequence in order: the first rotation in the
    /// sequence is applied first.
    /// </summary>
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        foreach (var rotation in _mapList)
            vector = rotation.MapVector(vector);

        return vector;
    }


    /// <summary>
    /// Gets the vector to vector rotation sequence inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence GetVectorToVectorRotationSequenceInverse()
    {
        if (_mapList.Count == 0)
            return this;

        var rotationList =
            ((IEnumerable<LinFloat64PlanarRotation>)_mapList)
            .Reverse()
            .Select(r => r.GetInversePlanarRotation())
            .ToList();

        return new LinFloat64PlanarRotationSequence(VSpaceDimensions, rotationList);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Rotation GetInverseRotation()
    {
        return GetVectorToVectorRotationSequenceInverse();
    }

    /// <summary>
    /// Create a new sequence containing the minimum number of pair-wise
    /// orthogonal rotations equivalent to this one
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotationSequence ReduceSequence()
    {
        return ToMatrix(VSpaceDimensions, VSpaceDimensions).GetVectorToVectorRotationSequence();
    }

    /// <inheritdoc />
    public override LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence()
    {
        var reflection =
            LinFloat64HyperPlaneNormalReflectionSequence.Create(VSpaceDimensions);

        foreach (var rotation in _mapList)
        {
            var (r1, r2) =
                rotation.GetHyperPlaneReflectionPair();

            reflection
                .AppendMap(r1)
                .AppendMap(r2);
        }

        return reflection;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64PlanarRotationSequence ToVectorToVectorRotationSequence()
    {
        return this;
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public override SimpleRotationSequence ToSimpleVectorRotationSequence()
    //{
    //    var rotation = SimpleRotationSequence.Create(Dimensions);

    //    foreach (var rotationVectors in _rotationList)
    //        rotation.AppendRotation(rotationVectors);

    //    return rotation;
    //}


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Matrix<double> GetRotationMatrix()
    //{
    //    var columnList =
    //        Dimensions
    //            .GetRange()
    //            .Select(i => MapVectorBasis(i).MathNetVector);

    //    return Matrix<double>
    //        .Build
    //        .SparseOfColumnVectors(columnList);
    //}


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<LinFloat64PlanarRotation> GetEnumerator()
    {
        return _mapList.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Reflection;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;

/// <summary>
/// Represents a vector to vector rotation sequence 4-D.
/// </summary>
public sealed class LinFloat64VectorToVectorRotationSequence4D :
    LinFloat64RotationBase4D,
    IReadOnlyList<LinFloat64VectorToVectorRotation4D>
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
    /// Creates a vector to vector rotation sequence 4-D from rotation matrix.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotationSequence4D CreateFromRotationMatrix(SquareMatrix4 matrix)
    {
        return matrix.GetVectorToVectorRotationSequence4D();
    }

    /// <summary>
    /// Creates a vector to vector rotation sequence 4-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotationSequence4D Create()
    {
        return new LinFloat64VectorToVectorRotationSequence4D();
    }

    /// <summary>
    /// Creates a vector to vector rotation sequence 4-D.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotationSequence4D Create(LinFloat64VectorToVectorRotationBase4D rotation)
    {
        var rotationSequence =
            new LinFloat64VectorToVectorRotationSequence4D();

        rotationSequence.AppendMap(rotation);

        return rotationSequence;
    }

    /// <summary>
    /// Creates a vector to vector rotation sequence 4-D random.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64VectorToVectorRotationSequence4D CreateRandom(Random random, int dimensions, int count)
    {
        var rotationSequence = new LinFloat64VectorToVectorRotationSequence4D();

        for (var i = 0; i < count; i++)
        {
            var u = random.GetLinVector4D();
            var v = random.GetLinVector4D();
            var angle = random.GetPolarAngle();

            rotationSequence.AppendMap(
                LinFloat64VectorToVectorRotation4D.Create(u, v, angle)
            );
        }

        return rotationSequence;
    }

    /// <summary>
    /// Creates a vector to vector rotation sequence 4-D random orthogonal.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64VectorToVectorRotationSequence4D CreateRandomOrthogonal(Random random, int dimensions, int count)
    {
        if (count > dimensions / 2)
            throw new ArgumentOutOfRangeException(nameof(count));

        var rotationSequence = new LinFloat64VectorToVectorRotationSequence4D();

        var vectorList =
            random.GetMathNetOrthonormalVectors(dimensions, 2 * count);

        for (var i = 0; i < count; i++)
        {
            var u = vectorList[2 * i].ToVector4D();
            var v = vectorList[2 * i + 1].ToVector4D();
            var angle = random.GetPolarAngle();

            rotationSequence.AppendMap(
                LinFloat64VectorToVectorRotation4D.Create(u, v, angle)
            );
        }

        return rotationSequence;
    }


    private readonly List<LinFloat64VectorToVectorRotation4D> _mapList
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
    public LinFloat64VectorToVectorRotation4D this[int index]
        => _mapList[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorToVectorRotationSequence4D()
    {
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorToVectorRotationSequence4D(List<LinFloat64VectorToVectorRotation4D> rotationList)
    {
        _mapList = rotationList;
    }


    //private static Triplet<double[]> GetRotationVectorsTriplet(double[] sourceVector, double[] targetVector)
    //{
    //    Debug.Assert(
    //        sourceVector.Length == targetVector.Length &&
    //        sourceVector.GetVectorNormSquared().IsNearOne() &&
    //        targetVector.GetVectorNormSquared().IsNearOne()
    //    );

    //    var angleCos = targetVector.ESp(sourceVector).Clamp(-1d, 1d);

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
    public LinFloat64VectorToVectorRotationSequence4D AppendMap(LinFloat64Vector4D sourceVector, LinFloat64Vector4D targetVector)
    {
        _mapList.Add(
            LinFloat64VectorToVectorRotation4D.Create(sourceVector, targetVector)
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
    public LinFloat64VectorToVectorRotationSequence4D AppendMap(LinFloat64Vector4D sourceVector, LinFloat64Vector4D targetVector, ILinFloat64Angle angle)
    {
        _mapList.Add(
            LinFloat64VectorToVectorRotation4D.Create(sourceVector, targetVector, angle)
        );

        return this;
    }

    /// <summary>
    /// Appends the map.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotationSequence4D AppendMap(LinFloat64VectorToVectorRotationBase4D rotation)
    {
        if (rotation.VSpaceDimensions != VSpaceDimensions)
            throw new ArgumentException();

        var r2 =
            rotation as LinFloat64VectorToVectorRotation4D
            ?? LinFloat64VectorToVectorRotation4D.Create(rotation.SourceVector, rotation.TargetVector);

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
    public LinFloat64VectorToVectorRotationSequence4D PrependMap(LinFloat64Vector4D sourceVector, LinFloat64Vector4D targetVector)
    {
        _mapList.Insert(
            0,
            LinFloat64VectorToVectorRotation4D.Create(sourceVector, targetVector)
        );

        return this;
    }

    /// <summary>
    /// Prepends the map.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotationSequence4D PrependMap(LinFloat64VectorToVectorRotationBase4D rotation)
    {
        if (rotation.VSpaceDimensions != VSpaceDimensions)
            throw new ArgumentException();

        var r2 =
            rotation as LinFloat64VectorToVectorRotation4D
            ?? LinFloat64VectorToVectorRotation4D.Create(rotation.SourceVector, rotation.TargetVector);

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
    public LinFloat64VectorToVectorRotationSequence4D InsertMap(int index, LinFloat64Vector4D sourceVector, LinFloat64Vector4D targetVector)
    {
        _mapList.Insert(
            index,
            LinFloat64VectorToVectorRotation4D.Create(sourceVector, targetVector)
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
    public LinFloat64VectorToVectorRotationSequence4D InsertMap(int index, LinFloat64VectorToVectorRotationBase4D rotation)
    {
        if (rotation.VSpaceDimensions != VSpaceDimensions)
            throw new ArgumentException();

        var r2 =
            rotation as LinFloat64VectorToVectorRotation4D
            ?? LinFloat64VectorToVectorRotation4D.Create(rotation.SourceVector, rotation.TargetVector);

        _mapList.Insert(index, r2);

        return this;
    }

    /// <summary>
    /// Appends the maps.
    /// </summary>
    /// <param name="rotationList">The rotation list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotationSequence4D AppendMaps(IEnumerable<LinFloat64VectorToVectorRotation4D> rotationList)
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
    public LinFloat64VectorToVectorRotationSequence4D PrependMaps(IEnumerable<LinFloat64VectorToVectorRotation4D> rotationList)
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
    public LinFloat64VectorToVectorRotationSequence4D InsertMaps(int index, IEnumerable<LinFloat64VectorToVectorRotation4D> rotationList)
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
            var u1 = _mapList[i].SourceVector;
            var v1 = _mapList[i].TargetVector;

            for (var j = i + 1; j < _mapList.Count; j++)
            {
                var u2 = _mapList[j].SourceVector;
                var v2 = _mapList[j].TargetVector;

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
            var u = rotation.SourceVector;
            var t = rotation.TargetOrthogonalVector;
            var v = rotation.TargetVector;

            //var r = vector.ESp(TargetOrthogonalVector);
            //var s = vector.ESp(SourceVector);

            //return vector - (r + s) * SourceVector - (r - s) * TargetVector;

            var r = vector.VectorDot(t);
            var s = vector.VectorDot(u);
            var rsPlus = r + s;
            var rsMinus = r - s;

            for (var i = 0; i < VSpaceDimensions; i++)
                vector[i] -= rsPlus * u[i] + rsMinus * v[i];
        }

        return vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        if (_mapList.Count == 0)
            return LinFloat64Vector4D.BasisVectors[basisIndex];

        var composer = LinFloat64Vector4DComposer
            .Create()
            .SetTerm(basisIndex, 1d);

        foreach (var rotation in _mapList)
        {
            var u = rotation.SourceVector;
            var t = rotation.TargetOrthogonalVector;
            var v = rotation.TargetVector;

            //var r = vector.ESp(TargetOrthogonalVector);
            //var s = vector.ESp(SourceVector);

            //return vector - (r + s) * SourceVector - (r - s) * TargetVector;

            var r = composer.VectorDot(t);
            var s = composer.VectorDot(u);
            var rsPlus = r + s;
            var rsMinus = r - s;

            composer
                .AddVector(u, -rsPlus)
                .AddVector(v, -rsMinus);
        }

        return composer.GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        if (_mapList.Count == 0)
            return vector.ToLinVector4D();

        var composer = LinFloat64Vector4DComposer
            .Create()
            .SetVector(vector);

        foreach (var rotation in _mapList)
        {
            var u = rotation.SourceVector;
            var t = rotation.TargetOrthogonalVector;
            var v = rotation.TargetVector;

            //var r = vector.ESp(TargetOrthogonalVector);
            //var s = vector.ESp(SourceVector);

            //return vector - (r + s) * SourceVector - (r - s) * TargetVector;

            var r = composer.VectorDot(t);
            var s = composer.VectorDot(u);
            var rsPlus = r + s;
            var rsMinus = r - s;

            composer
                .AddVector(u, -rsPlus)
                .AddVector(v, -rsMinus);
        }

        return composer.GetVector();
    }


    /// <summary>
    /// Gets the vector to vector rotation sequence inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotationSequence4D GetVectorToVectorRotationSequenceInverse()
    {
        if (_mapList.Count == 0)
            return this;

        var rotationList =
            ((IEnumerable<LinFloat64VectorToVectorRotation4D>)_mapList)
            .Reverse()
            .Select(r => r.GetVectorToVectorRotationInverse())
            .ToList();

        return new LinFloat64VectorToVectorRotationSequence4D(rotationList);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64RotationBase4D GetVectorRotationInverse()
    {
        return GetVectorToVectorRotationSequenceInverse();
    }

    /// <summary>
    /// Create a new sequence containing the minimum number of pair-wise
    /// orthogonal rotations equivalent to this one
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotationSequence4D ReduceSequence()
    {
        return this.ToSquareMatrix4().GetVectorToVectorRotationSequence4D();
    }

    /// <inheritdoc />
    public override LinFloat64HyperPlaneNormalReflectionSequence4D ToHyperPlaneReflectionSequence()
    {
        var reflection =
            LinFloat64HyperPlaneNormalReflectionSequence4D.Create();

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
    public override LinFloat64VectorToVectorRotationSequence4D ToVectorToVectorRotationSequence()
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
    public IEnumerator<LinFloat64VectorToVectorRotation4D> GetEnumerator()
    {
        return _mapList.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Reflection;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Composers;

/// <summary>
/// Represents a rotation composer 3-D.
/// </summary>
public sealed class LinFloat64RotationComposer3D :
    LinFloat64Rotation3D,
    IReadOnlyList<LinFloat64Rotation3D>
{
    /// <summary>
    /// Creates a rotation composer 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64RotationComposer3D Create()
    {
        return new LinFloat64RotationComposer3D();
    }

    /// <summary>
    /// Creates a rotation composer 3-D from matrix.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64RotationComposer3D CreateFromMatrix(SquareMatrix3 matrix)
    {
        var composer = new LinFloat64RotationComposer3D();

        composer.AppendRotation(matrix.GetRotationPart());

        return composer;
    }

    /// <summary>
    /// Creates a rotation composer 3-D from rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64RotationComposer3D CreateFromRotation(LinFloat64Rotation3D rotation)
    {
        var composer = new LinFloat64RotationComposer3D();

        composer.AppendRotation(rotation);

        return composer;
    }

    /// <summary>
    /// Creates a rotation composer 3-D random.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64RotationComposer3D CreateRandom(Random random)
    {
        var composer = new LinFloat64RotationComposer3D();

        var u = random.GetLinVector3D();
        var v = random.GetLinVector3D();
        var angle = random.GetPolarAngle();

        composer.AppendRotation(
            LinFloat64PlanarRotation3D.CreateFromSpanningVectors(u, v, angle)
        );

        return composer;
    }


    private readonly List<LinFloat64Rotation3D> _rotationList
        = [];


    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => _rotationList.Count;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public LinFloat64Rotation3D this[int index]
        => _rotationList[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64RotationComposer3D()
    {
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64RotationComposer3D(IEnumerable<LinFloat64Rotation3D> rotationList)
    {
        _rotationList = rotationList.ToList();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _rotationList.All(r => r.IsValid());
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
    /// Appends the rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D AppendRotation(LinFloat64Rotation3D rotation)
    {
        if (rotation.IsIdentity())
            return this;

        _rotationList.Add(rotation);

        return this;
    }

    /// <summary>
    /// Appends the rotation.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="rotatedVector">The rotated vector.</param>
    /// <param name="useShortArc">The use short arc.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D AppendRotation(LinFloat64Vector3D vector, LinFloat64Vector3D rotatedVector, bool useShortArc = true)
    {
        return AppendRotation(
            LinFloat64PlanarRotation3D.CreateFromRotatedVector(
                vector,
                rotatedVector,
                useShortArc
            )
        );
    }

    /// <summary>
    /// Appends the rotation.
    /// </summary>
    /// <param name="spanningVector1">The spanning vector 1.</param>
    /// <param name="spanningVector2">The spanning vector 2.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D AppendRotation(LinFloat64Vector3D spanningVector1, LinFloat64Vector3D spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        return AppendRotation(
            LinFloat64PlanarRotation3D.CreateFromSpanningVectors(
                spanningVector1,
                spanningVector2,
                rotationAngle
            )
        );
    }

    /// <summary>
    /// Appends the basis alignment rotation.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    public LinFloat64RotationComposer3D AppendBasisAlignmentRotation(LinFloat64Vector3D vector1, LinFloat64Vector3D vector2)
    {
        if (vector1.IsNearZero() && vector2.IsNearZero())
            return this;

        if (vector2.IsNearZero())
            return AppendRotation(
                LinFloat64PlanarRotation3D.CreateFromRotatedVector(
                    vector1,
                    LinFloat64Vector3D.E1
                )
            );

        if (vector1.IsNearZero())
            return AppendRotation(
                LinFloat64PlanarRotation3D.CreateFromRotatedVector(
                    vector2,
                    LinFloat64Vector3D.E2
                )
            );

        // TODO: This needs handling of case where vector1 = -e1
        var rotation1 = LinFloat64PlanarRotation3D.CreateFromRotatedVector(
            vector1,
            LinBasisVector.Px.ToLinVector3D()
        );

        vector2 =
            ((LinFloat64ReflectionBase3D)rotation1).MapVector(vector2)
                .RejectOnAxis(LinBasisVector.Px);

        var rotation2 = LinFloat64PlanarRotation3D.CreateFromRotatedVector(
            vector2,
            LinBasisVector.Py.ToLinVector3D()
        );

        AppendRotation(rotation1);
        AppendRotation(rotation2);

        return this;
    }

    /// <summary>
    /// Prepends the rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D PrependRotation(LinFloat64Rotation3D rotation)
    {
        if (rotation.IsIdentity())
            return this;

        _rotationList.Insert(0, rotation);

        return this;
    }

    /// <summary>
    /// Inserts the rotation.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D InsertRotation(int index, LinFloat64Rotation3D rotation)
    {
        if (rotation.IsIdentity())
            return this;

        _rotationList.Insert(index, rotation);

        return this;
    }

    //public double[] MapVectorInPlace(double[] vector)
    //{
    //    foreach (var rotation in _rotationList)
    //    {
    //        var u = rotation.BasisVector1;
    //        var t = rotation.BasisVector2;
    //        var v = rotation.GetRotatedBasisVector1();

    //        //var r = vector.ESp(TargetOrthogonalVector);
    //        //var s = vector.ESp(SourceVector);

    //        //return vector - (r + s) * SourceVector - (r - s) * TargetVector;

    //        var r = vector.VectorDot(t);
    //        var s = vector.VectorDot(u);
    //        var rsPlus = r + s;
    //        var rsMinus = r - s;

    //        for (var i = 0; i < VSpaceDimensions; i++)
    //            vector[i] -= rsPlus * u[i] + rsMinus * v[i];
    //    }

    //    return vector;
    //}

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        return basisIndex switch
        {
            0 => MapVector(LinFloat64Vector3D.E1),
            1 => MapVector(LinFloat64Vector3D.E2),
            2 => MapVector(LinFloat64Vector3D.E3),
            _ => throw new IndexOutOfRangeException()
        };
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        return _rotationList.Aggregate(
            vector.ToLinVector3D(),
            (rotatedVector, rotation) =>
                rotation.MapVector(rotatedVector)
        );
    }


    /// <summary>
    /// Replaces in place with the the inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D SelfInverse()
    {
        if (_rotationList.Count == 0)
            return this;

        if (_rotationList.Count == 0)
            return this;

        var rotation = GetInverseRotation();

        _rotationList.Clear();

        return AppendRotation(rotation);
    }

    /// <summary>
    /// Reduce this sequence to the minimum number of pair-wise
    /// orthogonal rotations equivalent to this one
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D SelfReduce()
    {
        if (_rotationList.Count == 0)
            return this;

        var rotation = GetRotation();

        _rotationList.Clear();

        return AppendRotation(rotation);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Quaternion GetQuaternion()
    {
        return GetRotation().GetQuaternion();
    }

    /// <summary>
    /// Gets the rotation.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Rotation3D GetRotation()
    {
        return _rotationList.Count switch
        {
            0 => LinFloat64IdentityLinearMap3D.Instance,
            1 => _rotationList[0],
            _ => this.ToSquareMatrix3().GetPlanarRotation3D()
        };
    }

    /// <summary>
    /// Gets the planar rotation.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D GetPlanarRotation()
    {
        return _rotationList.Count == 0
            ? LinFloat64PlanarRotation3D.Identity
            : this.ToSquareMatrix3().GetPlanarRotation3D();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Rotation3D GetInverseRotation()
    {
        return _rotationList.Count switch
        {
            0 => LinFloat64IdentityLinearMap3D.Instance,
            1 => _rotationList[0].GetInverseRotation(),
            _ => this.ToSquareMatrix3().Transpose().GetRotationPart()
        };
    }

    /// <inheritdoc />
    public override LinFloat64HyperPlaneNormalReflectionSequence3D ToHyperPlaneReflectionSequence()
    {
        var reflection =
            LinFloat64HyperPlaneNormalReflectionSequence3D.Create();

        var (r1, r2) =
            GetPlanarRotation().GetHyperPlaneReflectionPair();

        reflection
            .AppendMap(r1)
            .AppendMap(r2);

        return reflection;
    }

    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<LinFloat64Rotation3D> GetEnumerator()
    {
        return _rotationList.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
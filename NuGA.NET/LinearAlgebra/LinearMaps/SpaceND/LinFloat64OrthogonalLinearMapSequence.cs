using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Composers;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.SubSpaces.SpaceND;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// A basic linear map is either a simple vector-to-vector rotation or a
/// directional vector scaling
/// </summary>
public sealed class LinFloat64OrthogonalLinearMapSequence :
    ILinFloat64UnilinearMap
{
    /// <summary>
    /// Creates an orthogonal linear map sequence.
    /// </summary>
    /// <param name="dimensions">The dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64OrthogonalLinearMapSequence Create(int dimensions)
    {
        return new LinFloat64OrthogonalLinearMapSequence(
            LinFloat64PlanarRotationSequence.Create(dimensions),
            LinFloat64HyperPlaneNormalReflectionSequence.Create(dimensions)
        );
    }

    /// <summary>
    /// Creates an orthogonal linear map sequence from matrix.
    /// CAUTION: this requires a full complex eigendecomposition of the
    /// matrix (O(n^3) with a large constant) and is only meaningful for
    /// (nearly) orthogonal matrices; avoid it for large n.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    public static LinFloat64OrthogonalLinearMapSequence CreateFromMatrix(Matrix<double> matrix)
    {
        if (matrix.RowCount != matrix.ColumnCount)
            throw new InvalidOperationException();

        Debug.Assert(
            matrix.Determinant().Abs().IsNearOne()
        );

        var dimensions = matrix.RowCount;
        var rotationSequence = LinFloat64PlanarRotationSequence.Create(dimensions);
        var reflectionSequence = LinFloat64HyperPlaneNormalReflectionSequence.Create(dimensions);

        var subspaceList =
            matrix.GetSimpleEigenSubspaces();

        foreach (var subspace in subspaceList)
        {
            if (subspace.SubspaceDimensions == 2)
            {
                var planeSubspace =
                    (LinFloat64PlaneSubspace)subspace.Subspace;

                // The phase of the eigenvalue alone does not fix the rotation sense: the
                // eigen-solver may return either member of the conjugate pair (λ or λ̄), and the
                // plane basis taken from its eigenvector flips orientation accordingly. Measure
                // the angle directly from the matrix in an orthonormalized plane basis (u, v):
                // cos θ = u·Mu, sin θ = v·Mu. This is convention-free and exact for orthogonal M.
                var sourceVector = planeSubspace.BasisVector1.ToUnitLinVector();
                var targetVector = planeSubspace.BasisVector2;
                targetVector = targetVector.Subtract(sourceVector.Times(sourceVector.ESp(targetVector)));
                targetVector = targetVector.Subtract(sourceVector.Times(sourceVector.ESp(targetVector)));
                targetVector = targetVector.ToUnitLinVector();

                var mappedSource = MapDense(matrix, sourceVector, dimensions);
                var angle = LinFloat64PolarAngle.FromVector(
                    sourceVector.ESp(mappedSource),
                    targetVector.ESp(mappedSource)
                );

                if (angle.IsZero())
                    continue;

                rotationSequence.AppendMap(sourceVector, targetVector, angle);
            }
            else if (subspace.SubspaceDimensions == 1)
            {
                var scalingFactor =
                    subspace.EigenValue.Real;

                var scalingVector =
                    ((LinFloat64LineSubspace)subspace.Subspace).BasisVector;

                if (scalingFactor.IsNearMinusOne())
                    reflectionSequence.AppendMap(scalingVector);
                else
                    throw new InvalidOperationException();
            }
            else
                throw new InvalidOperationException();
        }

        return new LinFloat64OrthogonalLinearMapSequence(
            rotationSequence,
            reflectionSequence
        );
    }

    /// <summary>
    /// Applies a dense matrix to a sparse vector (helper for <see cref="CreateFromMatrix"/>).
    /// </summary>
    private static LinFloat64Vector MapDense(Matrix<double> matrix, LinFloat64Vector vector, int dimensions)
    {
        var composer = LinFloat64VectorComposer.Create();

        for (var i = 0; i < dimensions; i++)
        {
            var sum = 0d;
            foreach (var (j, x) in vector.IndexScalarPairs)
                if (j < dimensions) sum += matrix[i, j] * x;

            composer.SetTerm(i, sum);
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Creates an orthogonal linear map sequence random.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64OrthogonalLinearMapSequence CreateRandom(Random random, int dimensions, int count)
    {
        var matrix = LinFloat64HyperPlaneNormalReflectionSequence.CreateRandom(
            random,
            dimensions,
            count
        ).ToMatrix(dimensions, dimensions);

        return CreateFromMatrix(matrix);
    }

    /// <summary>
    /// Creates an orthogonal linear map sequence random orthogonal.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64OrthogonalLinearMapSequence CreateRandomOrthogonal(Random random, int dimensions, int count)
    {
        var mapSequence = Create(dimensions);

        var vectorList =
            random.GetMathNetOrthonormalVectors(dimensions, count);

        for (var i = 0; i < count / 2; i++)
        {
            var u = vectorList[2 * i].ToLinVector();
            var v = vectorList[2 * i + 1].ToLinVector();
            var angle = random.GetPolarAngle();

            mapSequence.RotationSequence.AppendMap(u, v, angle);
        }

        if (count.IsOdd())
        {
            var u = vectorList[^1].ToLinVector();

            mapSequence.ReflectionSequence.AppendMap(u);
        }

        return mapSequence;
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => RotationSequence.VSpaceDimensions;

    /// <summary>
    /// Gets a value indicating whether swaps handedness.
    /// </summary>
    public bool SwapsHandedness
        => ReflectionSequence.Count.IsOdd();

    /// <summary>
    /// Gets a value indicating whether this object is rotation.
    /// </summary>
    public bool IsRotation
        => ReflectionSequence.Count == 0;

    /// <summary>
    /// Gets a value indicating whether this object is reflection.
    /// </summary>
    public bool IsReflection
        => RotationSequence.Count == 0;

    /// <summary>
    /// Gets a value indicating whether this object is scaling.
    /// </summary>
    public bool IsScaling
        => RotationSequence.Count == 0 &&
           ReflectionSequence.Count == 0;

    /// <summary>
    /// Gets a value indicating whether this object has rotation.
    /// </summary>
    public bool HasRotation
        => RotationSequence.Count > 0;

    /// <summary>
    /// Gets a value indicating whether this object has reflection.
    /// </summary>
    public bool HasReflection
        => ReflectionSequence.Count > 0;

    /// <summary>
    /// Gets the rotation sequence.
    /// </summary>
    public LinFloat64PlanarRotationSequence RotationSequence { get; }

    /// <summary>
    /// Gets the reflection sequence.
    /// </summary>
    public LinFloat64HyperPlaneNormalReflectionSequence ReflectionSequence { get; }

    /// <summary>
    /// Gets the map count.
    /// </summary>
    public int MapCount
        => RotationSequence.Count +
           ReflectionSequence.Count;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64OrthogonalLinearMapSequence(LinFloat64PlanarRotationSequence rotationSequence, LinFloat64HyperPlaneNormalReflectionSequence reflectionSequence)
    {
        RotationSequence = rotationSequence;
        ReflectionSequence = reflectionSequence;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return RotationSequence.IsValid() &&
               ReflectionSequence.IsValid();
    }

    /// <summary>
    /// Determines whether this object is identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIdentity()
    {
        if (RotationSequence.Count == 0 && ReflectionSequence.Count == 0)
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
    /// Always true: the sequence is an orthogonal map.
    /// </summary>
    bool ILinFloat64UnilinearMap.IsReflection()
    {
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
    /// Always true: the sequence is an orthogonal map.
    /// </summary>
    public bool IsNearReflection(double tolerance = Float64Utils.DefaultTolerance)
    {
        return true;
    }

    /// <summary>
    /// Test if all rotation planes and reflection normals in this sequence
    /// are nearly pair-wise orthogonal
    /// </summary>
    /// <returns>The result.</returns>
    public bool IsNearOrthogonalMapsSequence(double tolerance = Float64Utils.DefaultTolerance)
    {
        if (ReflectionSequence.Count + 2 * RotationSequence.Count > VSpaceDimensions)
            return false;

        for (var i = 0; i < RotationSequence.Count; i++)
        {
            var u1 = RotationSequence[i].BasisVector1;
            var v1 = RotationSequence[i].MapBasisVector1();

            foreach (var reflection in ReflectionSequence)
            {
                var u2 = reflection.ReflectionNormal;

                if (!u1.IsNearOrthogonalTo(u2, tolerance))
                    return false;
                if (!v1.IsNearOrthogonalTo(u2, tolerance))
                    return false;
            }

            for (var j = i + 1; j < RotationSequence.Count; j++)
            {
                var u2 = RotationSequence[j].BasisVector1;
                var v2 = RotationSequence[j].MapBasisVector1();

                if (!u1.IsNearOrthogonalTo(u2, tolerance))
                    return false;
                if (!u1.IsNearOrthogonalTo(v2, tolerance))
                    return false;
                if (!v1.IsNearOrthogonalTo(u2, tolerance))
                    return false;
                if (!v1.IsNearOrthogonalTo(v2, tolerance))
                    return false;
            }
        }

        for (var i = 0; i < ReflectionSequence.Count; i++)
        {
            var u1 = ReflectionSequence[i].ReflectionNormal;

            for (var j = i + 1; j < ReflectionSequence.Count; j++)
            {
                var u2 = ReflectionSequence[j].ReflectionNormal;

                if (!u1.IsNearOrthogonalTo(u2, tolerance))
                    return false;
            }
        }

        return true;
    }


    /// <summary>
    /// Maps the vector in place.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double[] MapVectorInPlace(double[] vector)
    {
        if (RotationSequence.Count > 0)
            vector = RotationSequence.MapVectorInPlace(vector);

        if (ReflectionSequence.Count > 0)
            vector = ReflectionSequence.MapVectorInPlace(vector);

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
        var vector = basisIndex.ToLinVector();

        if (RotationSequence.Count > 0)
            vector = RotationSequence.MapVector(vector);

        if (ReflectionSequence.Count > 0)
            vector = ReflectionSequence.MapVector(vector);

        return vector;
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        var vector1 = vector;

        if (RotationSequence.Count > 0)
            vector1 = RotationSequence.MapVector(vector1);

        if (ReflectionSequence.Count > 0)
            vector1 = ReflectionSequence.MapVector(vector1);

        return vector1;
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
    /// Create a new sequence containing the minimum number of pair-wise
    /// orthogonal rotations and reflections equivalent to this one.
    /// CAUTION: this performs a full complex eigendecomposition of the
    /// equivalent n x n matrix and is far too slow for large n (minutes at
    /// n = 2000); only use it for small dimensions.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64OrthogonalLinearMapSequence ReduceSequence()
    {
        return CreateFromMatrix(ToMatrix(VSpaceDimensions, VSpaceDimensions));
    }


    /// <summary>
    /// Gets the basic linear map sequence inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64OrthogonalLinearMapSequence GetBasicLinearMapSequenceInverse()
    {
        var rotationSequence =
            RotationSequence.GetVectorToVectorRotationSequenceInverse();

        var reflectionSequence =
            ReflectionSequence.GetHyperPlaneReflectionSequenceInverse();

        return new LinFloat64OrthogonalLinearMapSequence(
            rotationSequence,
            reflectionSequence
        );
    }

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap GetInverseMap()
    {
        return GetBasicLinearMapSequenceInverse();
    }
}
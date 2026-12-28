using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The versors of a rotation and several vectors, in the space with three basis vectors of square 1 and one null basis
/// vector for each vector.</summary>
/// <remarks>
/// An extended pose has a rotation R from the body to the world and vectors of the world. By convention the first one is a velocity
/// and the second one is a position. The others are landmarks. The matrices [R T; 0 1] with the vectors as the columns of T multiply
/// as the versors do. The coordinates of a change are the rotation vector ω and then one vector for each vector of the state. For an
/// error on the body side all of them have components along the axes of the body.
/// </remarks>
public sealed class ExtendedPoseStates : VersorStates<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>
{
    private readonly CanonicalQuadraticSpace _space;
    private readonly RecentResults<CanonicalSimilitude, (RealMatrix, RealMatrix)> _parts;

    /// <summary>The extended poses with a number of vectors.</summary>
    public ExtendedPoseStates(int count = 2, ErrorSide side = ErrorSide.Body)
        : this(count > 0 ? CanonicalQuadraticSpace.FromSignature(3, 0, count) : throw new ArgumentException("An extended pose has at least one vector."), count, side)
    {
    }

    private ExtendedPoseStates(CanonicalQuadraticSpace space, int count, ErrorSide side) : base(space.GetCalculus().Space, side)
    {
        (_space, Count) = (space, count);
        _parts = new RecentResults<CanonicalSimilitude, (RealMatrix, RealMatrix)>(x =>
        {
            var m = GetMatrix(x);
            var r = m.SubMatrix(0, 3, 0, 3);

            return (r, -r * m.SubMatrix(3, Count, 0, 3).Transpose());
        });
    }

    /// <summary>The number of vectors.</summary>
    public int Count { get; }

    /// <inheritdoc />
    public override int Dimension => 3 + 3 * Count;

    /// <inheritdoc />
    public override VersorStates<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> WithSide(ErrorSide side)
        => side == Side ? this : new ExtendedPoseStates(_space, Count, side);

    /// <summary>The place of a vector in the coordinates of a change.</summary>
    public int GetOffset(int index) => index >= 0 && index < Count ? 3 + 3 * index
        : throw new ArgumentOutOfRangeException(nameof(index), "There is no vector with this index.");

    /// <summary>Independent errors with one standard deviation for the angle in radians and one for each vector.</summary>
    public Covariance GetCovariance(double angular, params double[] vectors) => vectors.Length == Count
        ? Covariance.FromDeviations(vectors.Prepend(angular).SelectMany(s => Enumerable.Repeat(s, 3)))
        : throw new ArgumentException($"Expected {Count} deviations of vectors.");

    // ------------------------------------------------------------------------------------------ encoder and decoder

    /// <summary>The versor of a rotation matrix and the vectors.</summary>
    public CanonicalSimilitude Encode(RealMatrix rotation, params IEnumerable<RealVector> vectors)
    {
        var t = vectors.ToArray();
        if (rotation.RowCount != 3 || rotation.ColumnCount != 3 || t.Length != Count || t.Any(v => v.Count != 3))
            throw new ArgumentException($"Expected a rotation matrix and {Count} vectors.");

        // The vectors are linear functions of the points, so their matrix is the inverse transpose of [R T; 0 1].
        var m = DenseMatrix.CreateIdentity(3 + Count);
        m.SetSubMatrix(0, 0, rotation);
        for (var i = 0; i < Count; i++) m.SetRow(3 + i, 0, 3, -rotation.TransposeThisAndMultiply(t[i]));

        return _space.SimilitudeFromIsometryMatrix(m, 1);
    }

    /// <summary>The rotation matrix, and a matrix with the vectors as columns.</summary>
    public (RealMatrix Rotation, RealMatrix Vectors) Decode(CanonicalSimilitude versor) => _parts.Get(versor);

    // --------------------------------------------------------------------------------------- matrices in closed form

    /// <summary>The matrix of x ↦ w × x.</summary>
    internal static RealMatrix Hat(RealVector w, int start = 0)
    {
        var (x, y, z) = (w[start], w[start + 1], w[start + 2]);

        return DenseMatrix.OfArray(new[,] { { 0, -z, y }, { z, 0, -x }, { -y, x, 0 } });
    }

    private protected override RealMatrix Combine(RealVector coordinates)
    {
        var c = new DenseMatrix(3 + Count, 3 + Count);
        c.SetSubMatrix(0, 0, Hat(coordinates));
        for (var i = 0; i < Count; i++)
            for (var a = 0; a < 3; a++)
                (c[a, 3 + i], c[3 + i, a]) = (coordinates[3 + 3 * i + a], -coordinates[3 + 3 * i + a]);

        return c;
    }

    private protected override RealMatrix Read(RealMatrix[] bivectors, double rounding = 0)
        => DenseMatrix.Create(Dimension, bivectors.Length, (row, p) => row switch
        {
            0 => bivectors[p][2, 1],
            1 => bivectors[p][0, 2],
            2 => bivectors[p][1, 0],
            _ => bivectors[p][row % 3, 2 + row / 3]
        });

    /// <summary>The matrix with the same block for every part, and one block from the rotation to each vector.</summary>
    private RealMatrix Blocks(RealMatrix diagonal, Func<int, RealMatrix> first)
    {
        var m = new DenseMatrix(Dimension, Dimension);
        for (var i = 0; i <= Count; i++) m.SetSubMatrix(3 * i, 3 * i, diagonal);
        for (var i = 0; i < Count; i++) m.SetSubMatrix(3 + 3 * i, 0, first(i));

        return m;
    }

    /// <inheritdoc />
    public override RealMatrix GetAdjoint(CanonicalSimilitude versor)
    {
        var (r, t) = Decode(versor);

        return Blocks(r, i => Hat(t.Column(i)) * r);
    }

    /// <inheritdoc />
    public override RealMatrix GetCommutatorMatrix(RealVector coordinates)
        => Blocks(Hat(coordinates), i => Hat(coordinates, 3 + 3 * i));

    /// <summary>The blocks of (exp(A) − 1)/A for the commutator matrix A times a sign.</summary>
    private (RealMatrix Diagonal, RealMatrix[] First) GetSeries(RealVector change, double sign)
    {
        var (w, first) = (sign * Hat(change), new RealMatrix[Count]);
        RealMatrix? diagonal = null;
        for (var i = 0; i < Count; i++)
        {
            var a = new DenseMatrix(6, 6);
            a.SetSubMatrix(0, 0, w);
            a.SetSubMatrix(3, 3, w);
            a.SetSubMatrix(3, 0, sign * Hat(change, 3 + 3 * i));
            var e = Phi(a);
            diagonal ??= e.SubMatrix(0, 3, 0, 3);
            first[i] = e.SubMatrix(3, 3, 0, 3);
        }

        return (diagonal!, first);
    }

    /// <inheritdoc />
    public override RealMatrix GetMoveDerivative(CanonicalSimilitude x, RealVector change)
    {
        var (diagonal, first) = GetSeries(change, IsBody ? -1 : 1);

        return Blocks(diagonal, i => first[i]);
    }

    /// <inheritdoc />
    public override RealMatrix GetStartDerivative(CanonicalSimilitude x, RealVector change)
    {
        var (diagonal, first) = GetSeries(change, IsBody ? 1 : -1);
        var inverse = diagonal.Inverse();

        return -Blocks(inverse, i => -inverse * first[i] * inverse);
    }

    /// <summary>A versor with rates as the versor and the coordinates of its rates on the body side.</summary>
    internal (CanonicalSimilitude Value, RealMatrix Rates) ReadBodyRates(SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> x)
    {
        var (value, rates) = ReadRates(x);

        return (value, IsBody ? rates : GetAdjoint(Space.Inverse(value)) * rates);
    }

    // ------------------------------------------------------------------------------------------- inertial navigation

    /// <summary>
    /// The state after a time with a constant angular velocity and a constant measured acceleration, both in the body. The result is
    /// exact.
    /// </summary>
    /// <remarks>
    /// An acceleration sensor at rest measures the opposite of gravity. For an error on the body side, the derivative by the state
    /// does not depend on the state, and the law δ' = F·δ is exact for errors of any size.
    /// </remarks>
    /// <param name="x">The state.</param>
    /// <param name="angularVelocity">The angular velocity.</param>
    /// <param name="acceleration">The measured acceleration.</param>
    /// <param name="time">The time.</param>
    /// <param name="gravity">The acceleration of gravity in the world.</param>
    /// <param name="slopes">
    /// The changes per second of the angular velocity and of the acceleration, for values that change linearly around their given means, or
    /// null for constant values. The first commutator of the Magnus expansion then corrects the result, and the error is of fifth order in
    /// the time. This is the coning and sculling correction of inertial navigation.
    /// </param>
    /// <returns>
    /// The state, the derivative F by a change of x, and the derivative by the six numbers of the sensor. The last one keeps the slopes
    /// fixed, as for a bias.
    /// </returns>
    public (CanonicalSimilitude State, RealMatrix Derivative, RealMatrix SensorDerivative) GetInertialStep(
        CanonicalSimilitude x, RealVector angularVelocity, RealVector acceleration, double time, RealVector gravity,
        (RealVector AngularVelocity, RealVector Acceleration)? slopes = null)
    {
        if (Count < 2) throw new InvalidOperationException("An inertial step needs a velocity and a position.");
        if (angularVelocity.Count != 3 || acceleration.Count != 3 || gravity.Count != 3) throw new ArgumentException("Expected vectors with 3 components.");

        RealVector offset = new DenseVector(3);
        var bySensor = new DenseMatrix(9, 6);
        for (var i = 0; i < 6; i++) bySensor[i, i] = 1.0;
        if (slopes is var (slopeW, slopeA))
        {
            // The correction is t²/12 times the commutator of L with its slope.
            var (hatW, hatA) = (time * time / 12.0 * Hat(slopeW), time * time / 12.0 * Hat(slopeA));
            bySensor.SetSubMatrix(0, 0, Identity(3) - hatW);
            bySensor.SetSubMatrix(3, 3, Identity(3) - hatW);
            bySensor.SetSubMatrix(3, 0, -hatA);
            (angularVelocity, acceleration, offset) = (angularVelocity - hatW * angularVelocity,
                acceleration - hatW * acceleration - hatA * angularVelocity, -time * time / 12.0 * slopeA);
        }

        // The step is the matrix exp(L). It has the block [1 t; 0 1] below, which moves the position with the velocity.
        var step = new DenseMatrix(5, 5) { [3, 4] = time };
        step.SetSubMatrix(0, 0, time * Hat(angularVelocity));
        step.SetColumn(3, 0, 3, time * acceleration);
        step.SetColumn(4, 0, 3, time * offset);
        var e = step.ExpViaPade().Result;
        var turn = e.SubMatrix(0, 3, 0, 3);
        var (r, t) = Decode(x);
        var vectors = t.EnumerateColumns().ToArray();
        (vectors[0], vectors[1]) = (vectors[0] + r * e.Column(3, 0, 3) + time * gravity,
            vectors[1] + r * e.Column(4, 0, 3) + time * vectors[0] + 0.5 * time * time * gravity);
        var y = Encode(r * turn, vectors);

        // The commutator with L on (ω, velocity, position).
        var l = new DenseMatrix(9, 9);
        for (var i = 0; i < 3; i++)
        {
            l.SetSubMatrix(3 * i, 3 * i, -time * Hat(angularVelocity));
            l[6 + i, 3 + i] = time;
        }

        l.SetSubMatrix(3, 0, -time * Hat(acceleration));
        l.SetSubMatrix(6, 0, -time * Hat(offset));
        var (exp, phi) = ExpAndPhi(l);
        var f = new DenseMatrix(Dimension, Dimension);
        f.SetSubMatrix(0, 0, exp);
        for (var i = 2; i < Count; i++) f.SetSubMatrix(3 + 3 * i, 3 + 3 * i, turn.Transpose());
        var g = new DenseMatrix(Dimension, 6);
        g.SetSubMatrix(0, 0, time * phi * bySensor);
        if (IsBody) return (y, f, g);

        var up = GetAdjoint(y);

        return (y, up * f * GetAdjoint(Space.Inverse(x)), up * g);
    }

    /// <summary>An inertial step for a filter of extended poses.</summary>
    /// <param name="angularVelocity">The angular velocity.</param>
    /// <param name="acceleration">The measured acceleration.</param>
    /// <param name="time">The time.</param>
    /// <param name="gravity">The acceleration of gravity in the world.</param>
    /// <param name="noise">The covariance of the six measured numbers, or null for zero.</param>
    public Func<CanonicalSimilitude, Prediction<CanonicalSimilitude>> GetInertialPrediction(
        RealVector angularVelocity, RealVector acceleration, double time, RealVector gravity, Covariance? noise = null) => x =>
    {
        var (y, f, g) = GetInertialStep(x, angularVelocity, acceleration, time, gravity);

        return new Prediction<CanonicalSimilitude>(y, f, (noise?.For(6) ?? Covariance.Zero(6)).Map(g));
    };

    /// <summary>Makes the measurements of an extended pose for a filter.</summary>
    public ExtendedPoseMeasurements Measurements => new(this);
}

/// <summary>
/// The ready measurements for an extended pose. The noise is the covariance of the numbers of one object, or of all numbers. A robust loss
/// gives each object its own weight.
/// </summary>
public sealed class ExtendedPoseMeasurements
{
    private readonly ExtendedPoseStates _states;

    internal ExtendedPoseMeasurements(ExtendedPoseStates states) => _states = states;

    /// <summary>Measured numbers of an extended pose.</summary>
    /// <param name="function">
    /// The function gets the rotation R and the vectors T. It returns the numbers and their derivative by the coordinates of a change
    /// on the body side: the rotation changes by R·[ω×], and a vector by R·u.
    /// </param>
    /// <param name="measured">The measured numbers. The values that are NaN are missing.</param>
    /// <param name="noise">The covariance of their errors.</param>
    /// <param name="invariantSide">The side of the error for which the derivative does not depend on the estimate, if there is one.</param>
    /// <param name="groupSize">The number of measured numbers in a row that belong to one object, or null if all belong together.</param>
    public StateMeasurement<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Function(
        Func<RealMatrix, RealMatrix, NumbersWithRates> function, RealVector measured, Covariance noise, ErrorSide? invariantSide = null,
        int? groupSize = null)
    {
        if (noise.Dimension > 0 && noise.Dimension < measured.Count && measured.Count % noise.Dimension == 0)
            noise = Covariance.Join(Enumerable.Repeat(noise, measured.Count / noise.Dimension));

        return StateMeasurement.OfNumbers<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>>(x =>
        {
            var (value, rates) = _states.ReadBodyRates(x);
            var (r, t) = _states.Decode(value);
            var (y, h) = function(r, t);

            return new NumbersWithRates(y, h * rates);
        }, measured, noise, invariantSide, groupSize);
    }

    /// <summary>
    /// Points or vectors of the world with the components of the body. The pairs of a factor and an index say which vectors of the
    /// state move them.
    /// </summary>
    private NumbersWithRates GetSeen(RealMatrix r, RealVector[] x, Func<int, (double Factor, int Index)[]> vectors)
    {
        var (y, h) = (new DenseVector(3 * x.Length), new DenseMatrix(3 * x.Length, _states.Dimension));
        for (var k = 0; k < x.Length; k++)
        {
            var seen = r.TransposeThisAndMultiply(x[k]);
            y.SetSubVector(3 * k, 3, seen);
            h.SetSubMatrix(3 * k, 0, ExtendedPoseStates.Hat(seen));
            foreach (var (factor, index) in vectors(k))
                for (var a = 0; a < 3; a++) h[3 * k + a, _states.GetOffset(index) + a] += factor;
        }

        return new NumbersWithRates(y, h);
    }

    private static RealVector Join(IEnumerable<RealVector> x) => DenseVector.OfEnumerable(x.SelectMany(v =>
        v.Count == 3 ? v : throw new ArgumentException("Expected vectors with 3 components.")));

    private static void CheckCounts(int a, int b)
    {
        if (a != b || a == 0) throw new ArgumentException("Expected one measured vector for each object.");
    }

    /// <summary>A measured vector of the state in the world.</summary>
    /// <param name="index">The index of the vector.</param>
    /// <param name="measured">The measured vector.</param>
    /// <param name="noise">The covariance of its error.</param>
    /// <param name="offset">The place of the sensor in the body, such as the place of a satellite antenna, or null for the origin.</param>
    public StateMeasurement<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Vector(
        int index, RealVector measured, Covariance noise, RealVector? offset = null)
    {
        var (o, column) = (offset ?? new DenseVector(3), _states.GetOffset(index));

        return Function((r, t) =>
        {
            var h = new DenseMatrix(3, _states.Dimension);
            h.SetSubMatrix(0, 0, -r * ExtendedPoseStates.Hat(o));
            h.SetSubMatrix(0, column, r);

            return new NumbersWithRates(t.Column(index) + r * o, h);
        }, measured, noise, ErrorSide.Body);
    }

    /// <summary>The measured velocity, with the components of the world or of the body.</summary>
    public StateMeasurement<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Velocity(
        RealVector measured, Covariance noise, Frame seenFrom = Frame.World) => seenFrom == Frame.World ? Vector(0, measured, noise)
        : Function((r, t) => GetSeen(r, [t.Column(0)], _ => [(1, 0)]), measured, noise, ErrorSide.World);

    /// <summary>The measured position in the world of a point of the body, the origin if the offset is null.</summary>
    public StateMeasurement<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Position(
        RealVector measured, Covariance noise, RealVector? offset = null) => Vector(1, measured, noise, offset);

    /// <summary>The positions of known points of the world as the body sees them. NaN means that a number is missing.</summary>
    public StateMeasurement<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Points(
        IReadOnlyList<RealVector> points, IReadOnlyList<RealVector> measured, Covariance noise)
    {
        CheckCounts(points.Count, measured.Count);

        return Function((r, t) => GetSeen(r, points.Select(p => p - t.Column(1)).ToArray(), _ => [(-1, 1)]), Join(measured), noise, ErrorSide.World, 3);
    }

    /// <summary>
    /// Known directions of the world as the body sees them, such as the magnetic field. All are used as unit vectors.
    /// </summary>
    public StateMeasurement<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Directions(
        IReadOnlyList<RealVector> directions, IReadOnlyList<RealVector> measured, Covariance noise)
    {
        CheckCounts(directions.Count, measured.Count);
        var x = directions.Select(v => v / v.L2Norm()).ToArray();

        return Function((r, _) => GetSeen(r, x, _ => []), Join(measured.Select(v => v / v.L2Norm())), noise, ErrorSide.World, 3);
    }

    /// <summary>The positions of landmarks of the state as the body sees them. The first landmark has the index 0.</summary>
    public StateMeasurement<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Landmarks(
        IReadOnlyList<int> indices, IReadOnlyList<RealVector> measured, Covariance noise)
    {
        CheckCounts(indices.Count, measured.Count);
        if (indices.Any(i => i < 0 || i >= _states.Count - 2))
            throw new ArgumentOutOfRangeException(nameof(indices), "There is no landmark with this index.");

        return Function((r, t) => GetSeen(r, indices.Select(i => t.Column(i + 2) - t.Column(1)).ToArray(), k => [(1, indices[k] + 2), (-1, 1)]),
            Join(measured), noise, ErrorSide.World, 3);
    }
}

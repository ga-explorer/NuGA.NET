using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The symmetry of the error of a pose that is measured with a set of points.</summary>
/// <remarks>
/// <para>
/// An isometry that maps the set of points to itself acts on the velocities of the body. If the errors of the points are equal in all
/// directions, then the information of the measurement commutes with this action. So entries of the covariance are zero, and others are
/// equal, for every size of the errors and every pose.
/// </para>
/// <para>
/// For a pose with the error on the body side, the markers are points of the body in its own coordinates, which a fixed sensor
/// measures. For the world side, they are fixed points in the coordinates of the world, which a sensor on the body measures.
/// </para>
/// </remarks>
public sealed class PoseSymmetry
{
    private PoseSymmetry(RealVector center, IReadOnlyList<RealMatrix> rotations, RealMatrix toCenter, FiniteMatrixGroup group)
    {
        (Center, Rotations, ToCenter, Modes) = (center, rotations, toCenter, new ModeDecomposition(group));
        var (n, random) = (toCenter.RowCount, new Random(1));
        var generic = DenseMatrix.Create(n, n, (_, _) => 2 * random.NextDouble() - 1);
        var average = group.Average(generic + generic.Transpose());
        Pattern = new bool[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                Pattern[i, j] = Math.Abs(average[i, j]) > 1e-9;
    }

    /// <summary>The symmetry for a pose and some points.</summary>
    /// <param name="states">The kind of the pose.</param>
    /// <param name="markers">The points.</param>
    /// <param name="kinds">Labels, or null. Give points with different variances different labels.</param>
    /// <param name="tolerance">The tolerance for the distances of the points, relative to the largest one.</param>
    public static PoseSymmetry Create<TSubspace, TBivector, TSimilitude>(
        MotorStates<TSubspace, TBivector, TSimilitude> states, IReadOnlyList<RealVector> markers, IReadOnlyList<int>? kinds = null,
        double tolerance = 1e-9) where TSubspace : class where TBivector : class where TSimilitude : class
    {
        var (n, count) = (states.SpaceDimensions, states.Dimension);
        if (markers.Count == 0 || markers.Any(p => p.Count != n)) throw new ArgumentException("The markers have the wrong dimension.");

        var velocities = Enumerable.Range(0, count).Select(i => states.GetVelocity(new DenseVector(count) { [i] = 1 })).ToArray();
        // A group without translations leaves the origin where it is.
        var hasLinear = velocities.Any(v => v.Linear.Any(x => x != 0));
        var center = hasLinear ? markers.Aggregate((a, b) => a + b) / markers.Count : new DenseVector(n);
        var rotations = GetMarkerSymmetries(markers.Select(p => p - center).ToArray(), kinds, tolerance);
        RealMatrix GetMatrix(Func<RigidVelocity, RigidVelocity> map) => DenseMatrix.OfColumnVectors(velocities.Select(v => states.GetChange(map(v))));

        var toCenter = hasLinear ? GetMatrix(v => new(v.Linear + v.Angular * center + v.Scale * center, v.Angular, v.Scale)) : DenseMatrix.CreateIdentity(count);
        var actions = rotations.Select(r => GetMatrix(v => new(r * v.Linear, r * v.Angular * r.Transpose(), v.Scale))).ToArray();

        return new(center, rotations, toCenter, new FiniteMatrixGroup($"symmetry of {markers.Count} markers", GetGenerators(actions)));
    }

    /// <summary>The fixed point of the symmetries: the mean of the markers, or the origin for a group without translations.</summary>
    public RealVector Center { get; }

    /// <summary>The orthogonal matrices that map the markers to themselves.</summary>
    public IReadOnlyList<RealMatrix> Rotations { get; }

    /// <summary>The matrix of the change of coordinates to the velocity of the point <see cref="Center"/>.</summary>
    public RealMatrix ToCenter { get; }

    /// <summary>The modes of the coordinates at the centre.</summary>
    public ModeDecomposition Modes { get; }

    /// <summary>The action on the coordinates at the centre.</summary>
    public FiniteMatrixGroup Group => (FiniteMatrixGroup)Modes.Group;

    /// <summary>True for the entries of a covariance at the centre that can be different from zero.</summary>
    public bool[,] Pattern { get; }

    /// <summary>The covariance of the coordinates at the centre.</summary>
    public Covariance GetCenterCovariance(Covariance covariance) => covariance.Map(ToCenter);

    /// <summary>
    /// The largest entry of a covariance at the centre that does not have the symmetry, relative to its largest entry.
    /// </summary>
    public double GetDefect(Covariance covariance) => Modes.GetDefect(GetCenterCovariance(covariance).Matrix);

    /// <summary>The nearest covariance at the centre with the symmetry, in the coordinates of the pose.</summary>
    public Covariance Average(Covariance covariance)
        => Covariance.FromMatrix(Group.Average(GetCenterCovariance(covariance).Matrix)).Map(ToCenter.Inverse());

    /// <summary>The orthogonal matrices, also with reflections, that map a set of points to itself.</summary>
    /// <remarks>
    /// They leave the origin where it is, so subtract the centre of the points first. If the points do not span the space, the matrices
    /// also act on the directions that are orthogonal to all points. There, the result contains the signed permutations of an
    /// orthonormal basis, which have the same invariant matrices as all rotations.
    /// </remarks>
    /// <param name="points">The points.</param>
    /// <param name="kinds">Labels, or null. Only points with the same label can change places.</param>
    /// <param name="tolerance">The tolerance for the distances, relative to the largest distance from the origin.</param>
    public static IReadOnlyList<RealMatrix> GetMarkerSymmetries(IReadOnlyList<RealVector> points, IReadOnlyList<int>? kinds = null, double tolerance = 1e-9)
    {
        var (count, n) = (points.Count, points[0].Count);
        if (kinds is not null && kinds.Count != count) throw new ArgumentException("Each marker needs one label.");

        int GetKind(int i) => kinds?[i] ?? 0;
        var lengths = points.Select(p => p.L2Norm()).ToArray();
        var limit = tolerance * lengths.Max();
        var square = limit * lengths.Max();
        // Points that span the same space as all points. The ones with the fewest possible images come first.
        var images = Enumerable.Range(0, count)
            .Select(i => Enumerable.Range(0, count).Where(j => GetKind(i) == GetKind(j) && Math.Abs(lengths[i] - lengths[j]) <= limit).ToArray()).ToArray();
        var (chosen, basis) = (new List<int>(), new List<RealVector>());
        foreach (var i in Enumerable.Range(0, count).OrderBy(i => images[i].Length))
        {
            var rest = basis.Aggregate(points[i], (x, b) => x - b * (b * x));
            if (rest.L2Norm() <= Math.Max(1e-6 * lengths[i], limit)) continue;

            chosen.Add(i);
            basis.Add(rest / rest.L2Norm());
        }

        var k = chosen.Count;
        var across = k == 0
            ? Enumerable.Range(0, n).Select(i => (RealVector)new DenseVector(n) { [i] = 1 }).ToArray()
            : DenseMatrix.OfColumnVectors(basis).SafeSvd().U.EnumerateColumns().Skip(k).ToArray();
        var turns = GetSignedPermutations(across.Length)
            .Select(p => p.Select((t, i) => t.Sign * across[t.Index].OuterProduct(across[i])).Aggregate((RealMatrix)new DenseMatrix(n, n), (a, b) => a + b)).ToArray();
        var inverse = k == 0 ? null : DenseMatrix.OfColumnVectors(chosen.Select(i => points[i])).PseudoInverse();
        var found = new List<RealMatrix>();
        Search([]);

        return found;

        void Search(int[] targets)
        {
            if (targets.Length < k)
            {
                var i = chosen[targets.Length];
                foreach (var j in images[i])
                    if (targets.Select((b, a) => Math.Abs(points[i] * points[chosen[a]] - points[j] * points[b])).All(x => x <= 2 * square))
                        Search([.. targets, j]);

                return;
            }

            // The orthogonal matrix that maps the chosen points to their images.
            RealMatrix r = new DenseMatrix(n, n);
            if (k > 0)
            {
                var svd = (DenseMatrix.OfColumnVectors(targets.Select(j => points[j])) * inverse!).SafeSvd();
                r = svd.U.SubMatrix(0, n, 0, k) * svd.VT.SubMatrix(0, k, 0, n);
            }

            for (var i = 0; i < count; i++)
            {
                var image = r * points[i];
                if (!Enumerable.Range(0, count).Any(j => GetKind(i) == GetKind(j) && (image - points[j]).L2Norm() <= 10 * limit)) return;
            }

            found.AddRange(turns.Select(t => r + t));
        }
    }

    private static IEnumerable<(int Index, int Sign)[]> GetSignedPermutations(int n)
    {
        if (n == 0) return [[]];

        return GetSignedPermutations(n - 1).SelectMany(p => Enumerable.Range(0, n).SelectMany(i => new[] { 1, -1 }.Select(
            sign => p.Select(t => (t.Index < i ? t.Index : t.Index + 1, t.Sign)).Append((i, sign)).ToArray())));
    }

    /// <summary>Some of the matrices of a finite group that generate all of it.</summary>
    private static List<RealMatrix> GetGenerators(IReadOnlyList<RealMatrix> matrices)
    {
        static string GetKey(RealMatrix m) => string.Join(' ', m.Enumerate().Select(x => (long)Math.Round(1e6 * x)));

        var one = DenseMatrix.CreateIdentity(matrices[0].RowCount);
        var (result, known) = (new List<RealMatrix>(), new HashSet<string> { GetKey(one) });
        foreach (var m in matrices.Where(m => !known.Contains(GetKey(m))))
        {
            result.Add(m);
            known = [GetKey(one)];
            var next = new Queue<RealMatrix>([one]);
            while (next.TryDequeue(out var x))
                foreach (var y in result.Select(g => g * x))
                    if (known.Add(GetKey(y))) next.Enqueue(y);
        }

        return result.Count > 0 ? result : [one];
    }
}

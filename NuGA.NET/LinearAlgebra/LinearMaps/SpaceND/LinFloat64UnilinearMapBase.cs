using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;

/// <summary>
/// Base class for linear maps on R^n that are defined procedurally (rotations,
/// reflections, scalings and their sequences). A derived class only has to implement
/// <see cref="MapBasisVector"/>, <see cref="MapVector"/>, <see cref="VSpaceDimensions"/>,
/// <see cref="IsValid"/> and <see cref="GetInverseMap"/>; all the matrix conversions and
/// structural queries of <see cref="ILinFloat64UnilinearMap"/> are derived here from
/// the images of the basis vectors, so they are consistent with each other by
/// construction.
/// </summary>
/// <remarks>
/// The map acts as the identity on basis vectors with index at least
/// <see cref="VSpaceDimensions"/> (for the procedural maps in this namespace this is
/// automatic, as they only change a finite set of coordinates).
/// </remarks>
public abstract class LinFloat64UnilinearMapBase :
    ILinFloat64UnilinearMap
{
    /// <summary>
    /// The smallest n such that the map only changes the first n coordinates.
    /// </summary>
    public abstract int VSpaceDimensions { get; }

    /// <summary>
    /// True if the map reverses orientation (negative determinant). The default
    /// implementation computes the determinant of the VSpaceDimensions x
    /// VSpaceDimensions matrix of the map.
    /// </summary>
    public virtual bool SwapsHandedness
    {
        get
        {
            var n = VSpaceDimensions;

            return n > 0 && ToMatrix(n, n).Determinant() < 0d;
        }
    }

    /// <inheritdoc />
    public abstract bool IsValid();

    /// <summary>
    /// True if this is exactly the identity map. The default implementation compares
    /// the images of the basis vectors with the basis vectors exactly.
    /// </summary>
    public virtual bool IsIdentity()
    {
        return IsNearIdentity(0d);
    }

    /// <summary>
    /// True if this map is orthogonal (M^T M = I) exactly; the procedural orthogonal
    /// maps override this to return true without computation.
    /// </summary>
    public virtual bool IsReflection()
    {
        return IsNearReflection(0d);
    }

    /// <summary>
    /// True if the largest absolute entry of M - I is at most <paramref name="tolerance"/>.
    /// </summary>
    public virtual bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        var n = VSpaceDimensions;

        for (var j = 0; j < n; j++)
        {
            var column = MapBasisVector(j);

            if (Math.Abs(column[j] - 1d) > tolerance)
                return false;

            foreach (var (i, scalar) in column)
                if (i != j && Math.Abs(scalar) > tolerance)
                    return false;
        }

        return true;
    }

    /// <summary>
    /// True if this map is orthogonal (M^T M = I) within <paramref name="tolerance"/>:
    /// the images of the basis vectors are unit vectors and mutually orthogonal.
    /// </summary>
    public virtual bool IsNearReflection(double tolerance = Float64Utils.DefaultTolerance)
    {
        return IsNearOrthogonal(this, VSpaceDimensions, tolerance);
    }

    /// <inheritdoc />
    public abstract LinFloat64Vector MapBasisVector(int basisIndex);

    /// <inheritdoc />
    public abstract LinFloat64Vector MapVector(LinFloat64Vector vector);

    /// <summary>
    /// The images of the basis vectors e_0 .. e_{n-1}, n = <paramref name="vSpaceDimensions"/>;
    /// basis vectors mapped to zero are left out.
    /// </summary>
    public virtual IEnumerable<KeyValuePair<int, LinFloat64Vector>> GetMappedBasisVectors(int vSpaceDimensions)
    {
        return GetMappedBasisVectors(this, vSpaceDimensions);
    }

    /// <summary>
    /// The dense matrix of this map with the given size (column j is the image of e_j).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">
    /// The image of a basis vector has a non-zero component with index at least <paramref name="rowCount"/>.
    /// </exception>
    public virtual Matrix<double> ToMatrix(int rowCount, int colCount)
    {
        return ToMatrix(this, rowCount, colCount);
    }

    /// <summary>
    /// Same as <see cref="ToMatrix"/>.
    /// </summary>
    public virtual Matrix<double> ToArray(int rowCount, int colCount)
    {
        return ToMatrix(rowCount, colCount);
    }

    /// <summary>
    /// The sparse matrix form of this map restricted to the first
    /// <paramref name="vSpaceDimensions"/> basis vectors.
    /// </summary>
    public virtual LinFloat64UnilinearMap ToUnilinearMap(int vSpaceDimensions)
    {
        return ToUnilinearMap(this, vSpaceDimensions);
    }

    /// <inheritdoc />
    public abstract ILinFloat64UnilinearMap GetInverseMap();


    /// <summary>
    /// The images of e_0 .. e_{n-1} under <paramref name="map"/>, leaving out zero images.
    /// Shared implementation for maps that cannot derive from this class.
    /// </summary>
    internal static IEnumerable<KeyValuePair<int, LinFloat64Vector>> GetMappedBasisVectors(ILinFloat64UnilinearMap map, int vSpaceDimensions)
    {
        for (var j = 0; j < vSpaceDimensions; j++)
        {
            var column = map.MapBasisVector(j);

            if (!column.IsZero)
                yield return new KeyValuePair<int, LinFloat64Vector>(j, column);
        }
    }

    /// <summary>
    /// The dense matrix of <paramref name="map"/> computed from the images of the basis vectors.
    /// Shared implementation for maps that cannot derive from this class.
    /// </summary>
    internal static Matrix<double> ToMatrix(ILinFloat64UnilinearMap map, int rowCount, int colCount)
    {
        var matrix = Matrix<double>.Build.Dense(rowCount, colCount);

        for (var j = 0; j < colCount; j++)
        {
            foreach (var (i, scalar) in map.MapBasisVector(j))
            {
                if (i >= rowCount)
                    throw new ArgumentOutOfRangeException(
                        nameof(rowCount),
                        $"The linear map does not fit in a {rowCount} x {colCount} matrix"
                    );

                matrix[i, j] = scalar;
            }
        }

        return matrix;
    }

    /// <summary>
    /// The sparse matrix of <paramref name="map"/> restricted to the first n basis vectors.
    /// Shared implementation for maps that cannot derive from this class.
    /// </summary>
    internal static LinFloat64UnilinearMap ToUnilinearMap(ILinFloat64UnilinearMap map, int vSpaceDimensions)
    {
        return GetMappedBasisVectors(map, vSpaceDimensions)
            .ToDictionary(p => p.Key, p => p.Value)
            .ToLinUnilinearMap();
    }

    /// <summary>
    /// True if the images of e_0 .. e_{n-1} are orthonormal within the tolerance.
    /// Shared implementation for maps that cannot derive from this class.
    /// </summary>
    internal static bool IsNearOrthogonal(ILinFloat64UnilinearMap map, int n, double tolerance)
    {
        var columns = new LinFloat64Vector[n];

        for (var j = 0; j < n; j++)
        {
            columns[j] = map.MapBasisVector(j);

            if (Math.Abs(columns[j].L2NormSquared() - 1d) > tolerance)
                return false;

            for (var i = 0; i < j; i++)
                if (Math.Abs(columns[i].ESp(columns[j])) > tolerance)
                    return false;
        }

        return true;
    }
}

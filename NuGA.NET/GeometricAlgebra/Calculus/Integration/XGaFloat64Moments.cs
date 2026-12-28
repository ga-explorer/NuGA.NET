using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Forms;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.GeometricAlgebra.Calculus.Integration;

using RealMatrix = Matrix<double>;

/// <summary>The mass, the centroid and the second moments of a domain.</summary>
public sealed class XGaFloat64Moments
{
    private readonly RealMatrix _second;

    /// <summary>The moments from the integral of ρ (x, 1)(x, 1)ᵀ.</summary>
    internal XGaFloat64Moments(XGaFloat64Processor processor, RealMatrix total)
    {
        var n = total.RowCount - 1;
        Mass = total[n, n];
        if (Math.Abs(Mass) <= 1e-14 * total.Enumerate().Max(Math.Abs))
            throw new InvalidOperationException("The mass is zero, so there is no centroid.");

        var c = total.Column(n, 0, n) / Mass;
        Centroid = processor.Vector(c.ToArray());
        var s = total.SubMatrix(0, n, 0, n) - Mass * c.OuterProduct(c);
        _second = 0.5 * (s + s.Transpose());
    }

    /// <summary>∫ ρ |dX|: the length, area or volume if the density is 1.</summary>
    public double Mass { get; }

    /// <summary>The centre of mass.</summary>
    public XGaFloat64Vector Centroid { get; }

    /// <summary>The matrix ∫ ρ (x − p)(x − p)ᵀ |dX| for a point p, by default the centroid.</summary>
    public RealMatrix GetSecondMoment(XGaFloat64Vector? point = null)
    {
        if (point is null) return _second.Clone();
        var n = _second.RowCount;
        var d = DenseVector.Create(n, i => Centroid.GetTermScalarByIndex(i) - point.GetTermScalarByIndex(i));

        return _second + Mass * d.OuterProduct(d);
    }

    /// <summary>
    /// The inertia J of a body in three Euclidean dimensions: J(ω, ω)/2 is the energy of the rotation with the angular velocity ω about a
    /// point, by default the centroid.
    /// </summary>
    public BilinearForm<EuclideanQuadraticSpace> GetInertia(XGaFloat64Vector? point = null)
    {
        var s = GetSecondMoment(point);
        if (s.RowCount != 3 || !Centroid.Processor.IsEuclidean)
            throw new InvalidOperationException(
                "The inertia for an axis exists in three Euclidean dimensions. Use GetSecondMoment in other spaces.");

        return BilinearForm.FromMatrix(EuclideanQuadraticSpace.Euclidean(3), s.Trace() * DenseMatrix.CreateIdentity(3) - s);
    }
}

using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Calculus.Integration;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Forms;

using Jet = XGaFloat64MultivectorJet;

/// <summary>An alternating form of a fixed degree at every point of a flat space.</summary>
/// <remarks>
/// The components are a function of the position vector that works on multivectors with derivatives. So the exterior derivative is exact,
/// and it can be applied again.
/// <para>
/// The exterior derivative, the wedge product, the pullback and the integral do not need a metric. Only the codifferential, the
/// Laplacian, the Hodge dual and the conversions from and to fields do. Forms have up to 2ⁿ components, so they are for small dimensions.
/// </para>
/// </remarks>
public sealed class XGaFloat64DifferentialForm
{
    private readonly Func<Jet, Jet> _components;

    /// <summary>Creates a form from its components.</summary>
    /// <param name="processor">The geometric algebra.</param>
    /// <param name="vSpaceDimensions">The number of dimensions n of the space.</param>
    /// <param name="degree">The dimension of the curves, surfaces or solids that the form is for.</param>
    /// <param name="components">
    /// The components at a point, as the coefficients of a k-vector, see <see cref="XGaFloat64AlternatingForm"/>.
    /// </param>
    public XGaFloat64DifferentialForm(XGaFloat64Processor processor, int vSpaceDimensions, int degree, Func<Jet, Jet> components)
    {
        if (degree < 0 || degree > vSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(degree), "The degree is between 0 and the dimension.");

        Processor = processor;
        VSpaceDimensions = vSpaceDimensions;
        Degree = degree;
        _components = components;
    }

    /// <summary>The geometric algebra.</summary>
    public XGaFloat64Processor Processor { get; }

    /// <summary>The number of dimensions of the space.</summary>
    public int VSpaceDimensions { get; }

    /// <summary>The dimension of the curves, surfaces or solids that the form is for.</summary>
    public int Degree { get; }

    private XGaFloat64DifferentialForm With(int degree, Func<Jet, Jet> components) => new(Processor, VSpaceDimensions, degree, components);

    private static Jet Zero(Jet x) => Jet.Constant(x.Truncation, x.Processor.ScalarZero);

    // ------------------------------------------------------------------------------------------------------ factories

    /// <summary>A function with real values as a form of degree 0.</summary>
    public static XGaFloat64DifferentialForm Function(XGaFloat64Processor processor, int vSpaceDimensions, Func<Jet, Float64ScalarJet> f)
        => new(processor, vSpaceDimensions, 0, x => Jet.FromScalar(processor, f(x)));

    /// <summary>The same form at every point.</summary>
    public static XGaFloat64DifferentialForm Constant(XGaFloat64AlternatingForm form)
        => new(form.Processor, form.VSpaceDimensions, form.Degree, x => Jet.Constant(x.Truncation, form.Components));

    /// <summary>dxⁱ ∧ dxʲ ∧ ….</summary>
    public static XGaFloat64DifferentialForm Coordinate(XGaFloat64Processor processor, int vSpaceDimensions, params int[] indices)
        => Constant(XGaFloat64AlternatingForm.Coordinate(processor, vSpaceDimensions, indices));

    /// <summary>
    /// Σ f(x) dxⁱ ∧ dxʲ ∧ … from the functions f. For y dx − x dy the terms are ([0], x => x[1]) and ([1], x => -x[0]).
    /// </summary>
    public static XGaFloat64DifferentialForm FromComponents(
        XGaFloat64Processor processor, int vSpaceDimensions, int degree, params (int[] Indices, Func<Jet, Float64ScalarJet> Function)[] terms)
    {
        var blades = terms.Select(t => t.Indices.Length == degree
            ? XGaFloat64AlternatingForm.Coordinate(processor, vSpaceDimensions, t.Indices).Components
            : throw new ArgumentException($"Expected {degree} basis vectors for each term.", nameof(terms))).ToArray();

        return new XGaFloat64DifferentialForm(processor, vSpaceDimensions, degree, x =>
            terms.Select((t, i) => Jet.FromScalar(blades[i], t.Function(x))).Aggregate(Zero(x), (a, b) => a + b));
    }

    /// <summary>
    /// The form of a field of k-vectors by the inner product. For a vector field F it is v ↦ F·v, and its integral along a curve is the
    /// work of F.
    /// </summary>
    public static XGaFloat64DifferentialForm FromField(
        XGaFloat64Processor processor, int vSpaceDimensions, int degree, Func<Jet, Jet> field)
        => new(processor, vSpaceDimensions, degree, x => field(x).MapLinear(XGaFloat64FormUtils.Lower));

    /// <summary>
    /// The form of degree n − 1 whose integral over a hypersurface is the flux of a vector field. The integral over the boundary of V is
    /// the integral of ∂·F over V.
    /// </summary>
    /// <remarks>
    /// A surface has the orientation of its normal N if N followed by its tangent vectors has the orientation of the space.
    /// </remarks>
    public static XGaFloat64DifferentialForm Flux(XGaFloat64Processor processor, int vSpaceDimensions, Func<Jet, Jet> field)
    {
        var volume = XGaFloat64FormUtils.Volume(processor, vSpaceDimensions);

        return new XGaFloat64DifferentialForm(
            processor, vSpaceDimensions, vSpaceDimensions - 1, x => field(x).MapLinear(v => v.ELcp(volume)));
    }

    // -------------------------------------------------------------------------------------------------- values, algebra

    /// <summary>The components at a point that may carry derivatives.</summary>
    public Jet GetComponents(Jet x) => _components(x);

    private XGaFloat64KVector GetComponents(XGaFloat64Vector x)
        => _components(XGaFloat64FormUtils.Constant(x)).Value.GetKVectorPart(Degree);

    /// <summary>The form at a point.</summary>
    public XGaFloat64AlternatingForm At(XGaFloat64Vector x) => new(GetComponents(x), VSpaceDimensions);

    private XGaFloat64DifferentialForm Check(XGaFloat64DifferentialForm other)
        => other.Degree == Degree && other.VSpaceDimensions == VSpaceDimensions
            ? other
            : throw new ArgumentException("The forms have different degrees or dimensions.");

    /// <summary>The sum.</summary>
    public static XGaFloat64DifferentialForm operator +(XGaFloat64DifferentialForm a, XGaFloat64DifferentialForm b)
    {
        a.Check(b);

        return a.With(a.Degree, x => a._components(x) + b._components(x));
    }

    /// <summary>The difference.</summary>
    public static XGaFloat64DifferentialForm operator -(XGaFloat64DifferentialForm a, XGaFloat64DifferentialForm b) => a + -b;

    /// <summary>The negative.</summary>
    public static XGaFloat64DifferentialForm operator -(XGaFloat64DifferentialForm a) => a.With(a.Degree, x => -a._components(x));

    /// <summary>The product with a number.</summary>
    public static XGaFloat64DifferentialForm operator *(double factor, XGaFloat64DifferentialForm a)
        => a.With(a.Degree, x => a._components(x) * factor);

    /// <summary>The product with a function that has real values.</summary>
    public XGaFloat64DifferentialForm Times(Func<Jet, Float64ScalarJet> f) => With(Degree, x => _components(x) * f(x));

    /// <summary>α ∧ β.</summary>
    public XGaFloat64DifferentialForm Wedge(XGaFloat64DifferentialForm other)
        => Degree + other.Degree <= VSpaceDimensions
            ? With(Degree + other.Degree, x => _components(x).Op(other._components(x)))
            : With(VSpaceDimensions, Zero);

    /// <summary>ι_F ω for a vector field F.</summary>
    public XGaFloat64DifferentialForm InteriorProduct(Func<Jet, Jet> field) => Degree > 0
        ? With(Degree - 1, x => field(x).ELcp(_components(x)))
        : throw new InvalidOperationException("A form of degree 0 has no interior product.");

    // ------------------------------------------------------------------------------------------------------ derivatives

    /// <summary>The derivatives of the components by the coordinates.</summary>
    private Jet[] GetRates(Jet x) => GetRates(_components, x, VSpaceDimensions, out _);

    private static Jet[] GetRates(Func<Jet, Jet> f, Jet x, int n, out Jet value)
    {
        var result = new XGaFloat64Calculus.Evaluation(y => f(y[0]), JetTruncation.Directions(n), [x],
            _ => Enumerable.Range(0, n).Select(i => (i + 1, Jet.Constant(x.Truncation, x.Processor.VectorTerm(i)))));
        value = result.InnerDerivative(0);

        return Enumerable.Range(1, n).Select(result.InnerDerivative).ToArray();
    }

    /// <summary>dω. By Stokes' theorem its integral over a domain is the integral of ω over the boundary. d(dω) = 0.</summary>
    public XGaFloat64DifferentialForm ExteriorDerivative() => Degree == VSpaceDimensions
        ? With(Degree, Zero)
        : With(Degree + 1, x => GetRates(x).Select((r, i) => Processor.VectorTerm(i).Op(r)).Aggregate((a, b) => a + b));

    /// <summary>δω, of degree k − 1. For the form of a vector field F it is −∂·F. It is the adjoint of d.</summary>
    public XGaFloat64DifferentialForm Codifferential()
    {
        if (Degree == 0) return With(0, Zero);
        XGaFloat64FormUtils.RequireMetric(Processor, VSpaceDimensions);

        return With(Degree - 1, x => GetRates(x).Select((r, i) =>
        {
            var up = XGaFloat64FormUtils.Lower(Processor.VectorTerm(i));

            return r.MapLinear(c => up.ELcp(c));
        }).Aggregate(Zero(x), (a, b) => a - b));
    }

    /// <summary>∂²ω = −(dδ + δd)ω, the Laplacian of every component. It has the sign of the usual Laplacian of functions.</summary>
    public XGaFloat64DifferentialForm Laplacian()
    {
        XGaFloat64FormUtils.RequireMetric(Processor, VSpaceDimensions);
        if (Degree == 0) return -ExteriorDerivative().Codifferential();
        var first = Codifferential().ExteriorDerivative();

        return Degree == VSpaceDimensions ? -first : -(first + ExteriorDerivative().Codifferential());
    }

    /// <summary>⋆ω, see <see cref="XGaFloat64AlternatingForm.HodgeDual"/>.</summary>
    public XGaFloat64DifferentialForm HodgeDual()
        => With(VSpaceDimensions - Degree, x => _components(x).MapLinear(c => XGaFloat64FormUtils.Hodge(c, VSpaceDimensions)));

    /// <summary>The field of k-vectors whose <see cref="FromField"/> is this form.</summary>
    public Func<Jet, Jet> ToField() => x => _components(x).MapLinear(c => XGaFloat64FormUtils.Raise(c, VSpaceDimensions));

    /// <summary>
    /// f*ω along a map y ↦ f(y), such as a change of coordinates. The integral of f*ω over a domain is the integral of ω over the image
    /// of the domain.
    /// </summary>
    /// <param name="map">The map into the space of this form.</param>
    /// <param name="processor">The geometric algebra of y.</param>
    /// <param name="vSpaceDimensions">The number of dimensions of the space of y.</param>
    public XGaFloat64DifferentialForm PullBack(Func<Jet, Jet> map, XGaFloat64Processor processor, int vSpaceDimensions)
    {
        if (Degree > vSpaceDimensions)
            throw new ArgumentException("The pullback is zero, because the degree is larger than the dimension of the space of y.");

        return new XGaFloat64DifferentialForm(processor, vSpaceDimensions, Degree, y =>
        {
            var columns = GetRates(map, y, vSpaceDimensions, out var x);
            var rows = Enumerable.Range(0, VSpaceDimensions).Select(i => columns
                .Select((c, j) => Jet.FromScalar((XGaFloat64Multivector)processor.VectorTerm(j), c[i])).Aggregate((a, b) => a + b)).ToArray();

            return XGaFloat64FormUtils.Map(rows, _components(x), processor);
        });
    }

    // -------------------------------------------------------------------------------------------------------- integrals

    private Func<XGaFloat64Vector, XGaFloat64KVector, double> GetIntegrand(XGaFloat64IntegrationDomain domain)
    {
        if (domain.Dimension != Degree || domain.VSpaceDimensions != VSpaceDimensions)
            throw new ArgumentException($"A form of degree {Degree} needs a domain with {Degree} dimensions in the same space.", nameof(domain));

        return (x, blade) => GetComponents(x).Reverse().ESp(blade);
    }

    /// <summary>∫ ω over an oriented domain with the dimension of the degree.</summary>
    /// <param name="domain">The domain.</param>
    /// <param name="order">The number of Gauss nodes for every coordinate, or one number for each of them.</param>
    public double Integrate(XGaFloat64IntegrationDomain domain, params int[] order) => domain.IntegrateDirected(GetIntegrand(domain), order);

    /// <summary>The integral with an error estimate.</summary>
    public IntegralEstimate<double> IntegrateAdaptive(XGaFloat64IntegrationDomain domain, AdaptiveIntegrationOptions? options = null)
        => domain.IntegrateDirectedAdaptive(GetIntegrand(domain), options);

    /// <summary>
    /// Whether dω is zero at the given points, relative to the size of ω and its derivatives. This is a test at these points and not a
    /// proof.
    /// </summary>
    public bool IsClosed(IEnumerable<XGaFloat64Vector> points, double tolerance = 1e-10) => points.All(p =>
    {
        var rates = GetRates(XGaFloat64FormUtils.Constant(p)).Select(r => r.Value).ToArray();
        var total = rates.Select((r, i) => ((XGaFloat64Multivector)Processor.VectorTerm(i)).Op(r)).Aggregate((a, b) => a.Add(b));

        return total.EMagnitude() <= tolerance * (GetComponents(p).EMagnitude() + rates.Sum(r => r.EMagnitude()));
    });

    /// <summary>
    /// A form α with dα = ω for a closed form ω, by the formula of Poincaré. For the form of a conservative field it is the potential
    /// with the value 0 at the center.
    /// </summary>
    /// <remarks>
    /// ω must be closed and smooth on all segments from the center to the points of interest. α is an integral over the segment, so it is
    /// exact if the components are polynomials with a degree up to 2·order − k.
    /// </remarks>
    /// <param name="center">The center, or null for the origin.</param>
    /// <param name="order">The number of Gauss nodes.</param>
    public XGaFloat64DifferentialForm GetPotential(XGaFloat64Vector? center = null, int order = 16)
    {
        if (Degree == 0)
            throw new InvalidOperationException("A form of degree 0 has no potential.");

        XGaFloat64Multivector c = center ?? Processor.VectorZero;
        var rule = QuadratureRule.GaussLegendre(order);

        return With(Degree - 1, x =>
        {
            var d = x - c;

            return rule.Nodes.Select((node, i) =>
                    d.ELcp(_components(d * node[0] + c)) * (rule.Weights[i] * Math.Pow(node[0], Degree - 1)))
                .Aggregate((a, b) => a + b);
        });
    }

    /// <inheritdoc />
    public override string ToString() => $"{nameof(XGaFloat64DifferentialForm)}({Degree}, {VSpaceDimensions})";
}

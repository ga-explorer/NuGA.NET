using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal space.
/// </summary>
public class XGaFloat64ConformalSpace :
    XGaFloat64Space
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting conformal space.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalSpace Create(int vSpaceDimensions)
    {
        return new XGaFloat64ConformalSpace(vSpaceDimensions);
    }


    /// <inheritdoc />
    public override int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the conformal processor.
    /// </summary>
    public XGaFloat64ConformalProcessor ConformalProcessor
        => XGaFloat64Processor.Conformal;

    /// <inheritdoc />
    public override XGaFloat64Processor Processor
        => XGaFloat64Processor.Conformal;

    /// <summary>
    /// Gets the origin basis vector.
    /// </summary>
    public XGaFloat64Vector OriginBasisVector { get; }

    /// <summary>
    /// Gets the infinity basis vector.
    /// </summary>
    public XGaFloat64Vector InfinityBasisVector { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalSpace</c> type.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    internal XGaFloat64ConformalSpace(int vSpaceDimensions)
    {
        if (vSpaceDimensions < 2)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        VSpaceDimensions = vSpaceDimensions;
        
        OriginBasisVector =
            XGaFloat64Processor
                .Conformal
                .CreateVectorComposer()
                .SetVectorTerm(0, 0.5d)
                .SetVectorTerm(1, -0.5d)
                .GetVector();
        
        InfinityBasisVector = 
            XGaFloat64Processor
                .Conformal
                .CreateVectorComposer()
                .SetVectorTerm(0, 1d)
                .SetVectorTerm(1, 1d)
                .GetVector();
    }


    /// <summary>
    /// Convert a Euclidean position vector into a conformal null vector
    /// </summary>
    /// <param name="positionVector">The Euclidean position.</param>
    /// <returns>The IPNS point.</returns>
    public XGaFloat64ConformalIpnsPoint CreateIpnsPoint(params double[] positionVector)
    {
        if (positionVector.Length > VSpaceDimensions - 2)
            throw new InvalidOperationException();

        var processor = Processor;
        var composer = processor.CreateVectorComposer();
            
        var x2 = positionVector.Select(v => v * v).Sum();

        // e- part (basis vector 0, squares to -1): coefficient of o + (x^2/2) inf
        composer.SetVectorTerm(0, 0.5d * (x2 + 1d));

        // e+ part (basis vector 1, squares to +1)
        composer.SetVectorTerm(1, 0.5d * (x2 - 1d));

        // Euclidean part
        composer.SetVectorTerms(2, positionVector);
            
        return new XGaFloat64ConformalIpnsPoint(
            this,
            composer.GetVector()
        );
    }

    /// <summary>
    /// Creates the IPNS point.
    /// </summary>
    /// <param name="positionVector">The Euclidean position.</param>
    /// <returns>The IPNS point.</returns>
    public XGaFloat64ConformalIpnsPoint CreateIpnsPoint(XGaFloat64Vector positionVector)
    {
        if (positionVector.VSpaceDimensions > VSpaceDimensions - 2)
            throw new InvalidOperationException();
            
        var processor = Processor;
        var composer = processor.CreateVectorComposer();
            
        var x2 = positionVector.Scalars.Select(v => v * v).Sum();

        // e+ part
        composer.SetVectorTerm(0, 0.5d * (x2 + 1d));

        // e- part
        composer.SetVectorTerm(1, 0.5d * (x2 - 1d));

        // Euclidean part
        composer.SetTerms(
            positionVector.Select(p => 
                new KeyValuePair<IndexSet, double>(
                    p.Key.ShiftIndices(2), 
                    p.Value
                )
            )
        );
            
        return new XGaFloat64ConformalIpnsPoint(
            this,
            composer.GetVector()
        );
    }

    /// <summary>
    /// Creates the IPNS hyper sphere.
    /// </summary>
    /// <param name="centerPoint">The center point.</param>
    /// <param name="radiusSquared">The squared radius.</param>
    /// <returns>The IPNS hyper sphere.</returns>
    public XGaFloat64ConformalIpnsHyperSphere CreateIpnsHyperSphere(XGaFloat64Vector centerPoint, double radiusSquared)
    {
        if (centerPoint.VSpaceDimensions > VSpaceDimensions - 2)
            throw new InvalidOperationException();
            
        var processor = Processor;
        var composer = processor.CreateVectorComposer();
            
        var x2 = centerPoint.Scalars.Select(v => v * v).Sum() - radiusSquared;
            
        // e+ part
        composer.SetVectorTerm(0, 0.5d * (x2 + 1d));

        // e- part
        composer.SetVectorTerm(1, 0.5d * (x2 - 1d));
            
        // Euclidean part
        composer.SetTerms(
            centerPoint.Select(p => 
                new KeyValuePair<IndexSet, double>(
                    p.Key.ShiftIndices(2), 
                    p.Value
                )
            )
        );

        return new XGaFloat64ConformalIpnsHyperSphere(
            this,
            composer.GetVector()
        );
    }

    /// <summary>
    /// Creates the IPNS hyper plane.
    /// </summary>
    /// <param name="normal">The normal vector.</param>
    /// <param name="delta">The signed distance from the origin.</param>
    /// <returns>The IPNS hyper plane.</returns>
    public XGaFloat64ConformalIpnsHyperPlane CreateIpnsHyperPlane(XGaFloat64Vector normal, double delta)
    {
        if (normal.VSpaceDimensions > VSpaceDimensions - 2)
            throw new InvalidOperationException();
            
        var processor = Processor;
        var composer = processor.CreateVectorComposer();
            
        // e+ part
        composer.SetVectorTerm(0, delta);

        // e- part
        composer.SetVectorTerm(1, delta);
            
        // Euclidean part
        composer.SetTerms(
            normal.Select(p => 
                new KeyValuePair<IndexSet, double>(
                    p.Key.ShiftIndices(2), 
                    p.Value
                )
            )
        );

        return new XGaFloat64ConformalIpnsHyperPlane(
            this,
            composer.GetVector()
        );
    }


    /// <summary>
    /// Computes the outer product P0 ^ P1 ^ ... of the null vectors of some points as
    /// P0 ^ (P1 - P0) ^ (P2 - P0) ^ .... The two are equal, but in the second form each difference
    /// is d + m inf with d = p - p0 and m = d . (p + p0) / 2, which has no cancellation. Points that
    /// are close to each other compared with their distance from the origin keep their accuracy.
    /// </summary>
    /// <param name="points">The Euclidean points.</param>
    /// <returns>The outer product of the null vectors.</returns>
    private XGaFloat64KVector OpOfPoints(IReadOnlyList<XGaFloat64Vector> points)
    {
        XGaFloat64KVector result = CreateIpnsPoint(points[0]).Vector;

        foreach (var (d, m) in GetPointDifferences(points))
            result = result.Op(EncodeEuclideanBlade(d) + InfinityBasisVector.Times(m)).GetKVectorPart(result.Grade + 1);

        return result;
    }

    /// <summary>
    /// Computes the outer product P0 ^ P1 ^ ... ^ inf of the null vectors of some points. The
    /// infinity parts of the points vanish in it, so they are left out instead of being cancelled.
    /// </summary>
    /// <param name="points">The Euclidean points.</param>
    /// <returns>The outer product of the null vectors and the infinity vector.</returns>
    private XGaFloat64KVector OpOfPointsAndInfinity(IReadOnlyList<XGaFloat64Vector> points)
    {
        var point = OriginBasisVector + EncodeEuclideanBlade(points[0]).GetVectorPart();
        XGaFloat64KVector result = point;

        foreach (var (d, _) in GetPointDifferences(points))
            result = result.Op(EncodeEuclideanBlade(d));

        return result.Op(InfinityBasisVector);
    }

    private static IEnumerable<(XGaFloat64Vector Difference, double InfinityPart)> GetPointDifferences(IReadOnlyList<XGaFloat64Vector> points)
    {
        for (var i = 1; i < points.Count; i++)
        {
            var d = points[i] - points[0];

            yield return (d, 0.5d * d.ESp(points[i] + points[0]));
        }
    }

    /// <summary>
    /// Creates the OPNS round.
    /// </summary>
    /// <param name="points">The points.</param>
    /// <returns>The OPNS round.</returns>
    public XGaFloat64ConformalOpnsRound CreateOpnsRound(params XGaFloat64Vector[] points)
    {
        if (points.Length < 2 || points.Length > VSpaceDimensions - 1)
            throw new InvalidOperationException();

        var kVector = 
            OpOfPoints(points);

        return new XGaFloat64ConformalOpnsRound(this, kVector);
    }

    /// <summary>
    /// Creates the OPNS hyper sphere.
    /// </summary>
    /// <param name="points">The points.</param>
    /// <returns>The OPNS hyper sphere.</returns>
    public XGaFloat64ConformalOpnsHyperSphere CreateOpnsHyperSphere(params XGaFloat64Vector[] points)
    {
        if (points.Length != VSpaceDimensions - 1)
            throw new InvalidOperationException();

        var kVector = 
            OpOfPoints(points);

        return new XGaFloat64ConformalOpnsHyperSphere(this, kVector);
    }

    /// <summary>
    /// Creates the OPNS flat.
    /// </summary>
    /// <param name="points">The points.</param>
    /// <returns>The OPNS flat.</returns>
    public XGaFloat64ConformalOpnsFlat CreateOpnsFlat(params XGaFloat64Vector[] points)
    {
        if (points.Length < 2 || points.Length >= VSpaceDimensions - 1)
            throw new InvalidOperationException();

        var kVector = 
            OpOfPointsAndInfinity(points);

        return new XGaFloat64ConformalOpnsFlat(this, kVector);
    }

    /// <summary>
    /// Embeds a blade of the Euclidean space, with basis vectors at indices 0, 1, ..., in the
    /// conformal space, where these basis vectors are stored at indices 2, 3, ...
    /// </summary>
    private XGaFloat64KVector EncodeEuclideanBlade(XGaFloat64KVector blade)
    {
        var composer = Processor.CreateKVectorComposer(blade.Grade);

        foreach (var (id, scalar) in blade.IdScalarPairs)
            composer.SetTerm(id.ShiftIndices(2), scalar);

        return composer.GetKVector();
    }

    /// <summary>
    /// Creates the OPNS flat.
    /// </summary>
    /// <param name="positionVector">The Euclidean position.</param>
    /// <param name="directionBlade">The direction blade.</param>
    /// <returns>The OPNS flat.</returns>
    public XGaFloat64ConformalOpnsFlat CreateOpnsFlat(XGaFloat64Vector positionVector, XGaFloat64KVector directionBlade)
    {
        if (positionVector.VSpaceDimensions > VSpaceDimensions - 2)
            throw new InvalidOperationException();

        if (directionBlade.VSpaceDimensions > VSpaceDimensions - 2)
            throw new InvalidOperationException();

        var kVector = 
            CreateIpnsPoint(positionVector)
                .Vector
                .Op(EncodeEuclideanBlade(directionBlade))
                .Op(InfinityBasisVector);

        return new XGaFloat64ConformalOpnsFlat(this, kVector);
    }

    /// <summary>
    /// Creates the OPNS direction.
    /// </summary>
    /// <param name="directionBlade">The direction blade.</param>
    /// <returns>The OPNS direction.</returns>
    public XGaFloat64ConformalOpnsDirection CreateOpnsDirection(XGaFloat64KVector directionBlade)
    {
        if (directionBlade.VSpaceDimensions > VSpaceDimensions - 2)
            throw new InvalidOperationException();

        var kVector = EncodeEuclideanBlade(directionBlade).Op(InfinityBasisVector);

        return new XGaFloat64ConformalOpnsDirection(this, kVector);
    }

    /// <summary>
    /// Creates the OPNS hyper plane.
    /// </summary>
    /// <param name="points">The points.</param>
    /// <returns>The OPNS hyper plane.</returns>
    public XGaFloat64ConformalOpnsHyperPlane CreateOpnsHyperPlane(params XGaFloat64Vector[] points)
    {
        if (points.Length != VSpaceDimensions - 2)
            throw new InvalidOperationException();

        var kVector = 
            OpOfPointsAndInfinity(points);

        return new XGaFloat64ConformalOpnsHyperPlane(this, kVector);
    }
}
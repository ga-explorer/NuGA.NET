using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.GeometricAlgebra.Subspaces;

/// <summary>
/// Initially use OPNS (i.e. direct) representation of subspaces
/// </summary>
public sealed class XGaFloat64Subspace :
    IXGaElement
{
    private readonly XGaFloat64KVector _blade;
    private readonly XGaFloat64KVector _bladeInverse;
    private readonly XGaFloat64KVector _bladePseudoInverse;

        
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor 
        => _blade.Processor;

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => _blade.Metric;

    /// <summary>
    /// Gets the subspace dimension.
    /// </summary>
    public int SubspaceDimension 
        => _blade.Grade;

    //public bool IsDirect { get; }

    //public bool IsDual 
    //    => !IsDirect;

    /// <summary>
    /// Gets the blade signature.
    /// </summary>
    public double BladeSignature { get; }

    /// <summary>
    /// Gets a value indicating whether this object is valid.
    /// </summary>
    public bool IsValid
        => true;

    /// <summary>
    /// Gets a value indicating whether this object is invalid.
    /// </summary>
    public bool IsInvalid 
        => false;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Subspace</c> type.
    /// </summary>
    /// <param name="blade">The blade.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Subspace(XGaFloat64KVector blade)
    {
        _blade = blade;
        BladeSignature = blade.SpSquared();
        _bladeInverse = blade / BladeSignature;
        _bladePseudoInverse = blade.VersorHermitianInverse();
    }
        

    bool IAlgebraicElement.IsValid()
    {
        return IsValid;
    }
        
    /// <summary>
    /// Gets the blade.
    /// </summary>
    /// <returns>The blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetBlade()
    {
        return _blade;
    }

    /// <summary>
    /// Gets the blade inverse.
    /// </summary>
    /// <returns>The blade inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetBladeInverse()
    {
        return _bladeInverse;
    }

    /// <summary>
    /// Gets the blade pseudo inverse.
    /// </summary>
    /// <returns>The blade pseudo inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetBladePseudoInverse()
    {
        return _bladePseudoInverse;
    }

    /// <summary>
    /// Projects the given operand.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <returns>The resulting subspace.</returns>
    public XGaFloat64Subspace Project(XGaFloat64Subspace subspace)
    {
        var a = GetBlade();
        var aInv = GetBladeInverse();
        var x = subspace.GetBlade();

        var blade =
            x.Lcp(aInv).Lcp(a);
            
        return new XGaFloat64Subspace(blade);
    }

    /// <summary>
    /// Reflects the given operand.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <returns>The resulting subspace.</returns>
    public XGaFloat64Subspace Reflect(XGaFloat64Subspace subspace)
    {
        var a = GetBlade();
        var aInv = GetBladeInverse();
        var x = subspace.GetBlade();

        // This assumes this subspace and the reflected subspace are represented using
        // direct blades
        //TODO: Implement all cases in table 7.1 page 201 in "Geometric Algebra for Computer Science"
        var isNegative = (x.Grade * (a.Grade + 1)).IsOdd();

        var axa = a.Gp(x).Gp(aInv).GetKVectorPart(subspace.SubspaceDimension);

        var blade = 
            isNegative ? -axa : axa;

        return new XGaFloat64Subspace(blade);
    }

    //public IGeoSubspace Rotate(IGeoSubspace subspace)
    //{
    //    if (Blade.Grade.IsOdd())
    //        throw new InvalidOperationException();

    //    //Debug.Assert(ScalarProcessor.IsOne(BladeSignature));

    //    var rotatedMv =
    //        GeometricProcessor.Gp(
    //            Blade,
    //            subspace.Blade, 
    //            BladeInverse
    //        ).GetKVectorPart(subspace.Blade.Grade);

    //    var blade = Blade.Grade.GradeHasNegativeReverse()
    //        ? GeometricProcessor.Negative(rotatedMv)
    //        : rotatedMv;

    //    return new GeoSubspace(GeometricProcessor, blade, subspace.IsDirect);
    //}

    /// <summary>
    /// Computes the versor product.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <returns>The resulting subspace.</returns>
    public XGaFloat64Subspace VersorProduct(XGaFloat64Subspace subspace)
    {
        return new XGaFloat64Subspace(
            VersorProduct(subspace.GetBlade())
        );
    }
        
    /// <summary>
    /// Computes the complement.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <returns>The resulting subspace.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Subspace Complement(XGaFloat64Subspace subspace)
    {
        if (subspace.SubspaceDimension > SubspaceDimension)
            throw new InvalidOperationException();

        var blade = 
            subspace.GetBlade().Lcp(GetBladeInverse());

        return new XGaFloat64Subspace(blade);
    }


    /// <summary>
    /// Tests if a multivector vanishes, exactly or relative to a given magnitude.
    /// </summary>
    private static bool Vanishes(XGaFloat64Multivector mv, double scale, bool nearZeroFlag)
    {
        if (mv.IsZero) return true;

        return nearZeroFlag && mv.EMagnitude() <= Float64Utils.DefaultTolerance * scale;
    }

    /// <summary>
    /// Determines whether this object contains the given element.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="nearZeroFlag">If true, coefficients are compared with a tolerance instead of exactly.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Contains(XGaFloat64Vector vector, bool nearZeroFlag = false)
    {
        return SubspaceDimension >= 1 &&
               Vanishes(
                   vector.Op(GetBlade()),
                   vector.EMagnitude() * GetBlade().EMagnitude(),
                   nearZeroFlag
               );
    }

    /// <summary>
    /// Determines whether this object contains the given element.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="nearZeroFlag">If true, coefficients are compared with a tolerance instead of exactly.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Contains(XGaFloat64Bivector mv, bool nearZeroFlag = false)
    {
        return SubspaceDimension >= 2 &&
               Vanishes(mv - Project(mv), mv.EMagnitude(), nearZeroFlag);
    }

    /// <summary>
    /// Determines whether this object contains the given element.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="nearZeroFlag">If true, coefficients are compared with a tolerance instead of exactly.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Contains(XGaFloat64KVector mv, bool nearZeroFlag = false)
    {
        return SubspaceDimension >= mv.Grade &&
               Vanishes(mv - Project(mv), mv.EMagnitude(), nearZeroFlag);
    }

    /// <summary>
    /// Determines whether this object contains the given element.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="nearZeroFlag">If true, coefficients are compared with a tolerance instead of exactly.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Contains(XGaFloat64Subspace mv, bool nearZeroFlag = false)
    {
        return Contains(mv.GetBlade(), nearZeroFlag);
    }


    /// <summary>
    /// Projects the given operand.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector Project(XGaFloat64Vector blade)
    {
        return blade
            .Lcp(GetBladeInverse())
            .Lcp(GetBlade())
            .GetVectorPart();
    }

    /// <summary>
    /// Projects the given operand.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector Project(XGaFloat64Bivector blade)
    {
        return blade
            .Lcp(GetBladeInverse())
            .Lcp(GetBlade())
            .GetBivectorPart();
    }

    /// <summary>
    /// Projects the given operand.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector Project(XGaFloat64KVector blade)
    {
        return blade
            .Lcp(GetBladeInverse())
            .Lcp(GetBlade());
    }


    /// <summary>
    /// Reflects the given operand.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector Reflect(XGaFloat64Vector blade)
    {
        // Sign (-1)^(x (a + 1)) of table 7.1 in "Geometric Algebra for Computer Science"
        // with x = 1, consistent with Reflect(subspace)
        return GetBlade()
            .Gp(SubspaceDimension.IsOdd() ? blade : -blade)
            .Gp(GetBladeInverse())
            .GetVectorPart();
    }

    /// <summary>
    /// Reflects the given operand.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector Reflect(XGaFloat64Bivector blade)
    {
        return GetBlade()
            .Gp(blade)
            .Gp(GetBladeInverse())
            .GetBivectorPart();
    }

    /// <summary>
    /// Reflects the given operand.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector Reflect(XGaFloat64KVector blade)
    {
        return GetBlade()
            .Gp(SubspaceDimension.IsOdd() ? blade : blade.GradeInvolution())
            .Gp(GetBladeInverse())
            .GetKVectorPart(blade.Grade);
    }


    /// <summary>
    /// Computes the versor product.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector VersorProduct(XGaFloat64Vector blade)
    {
        return GetBlade()
            .Gp(blade.GradeInvolution())
            .Gp(GetBladeInverse())
            .GetVectorPart();
    }

    /// <summary>
    /// Computes the versor product.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector VersorProduct(XGaFloat64Bivector blade)
    {
        return GetBlade()
            .Gp(blade.GradeInvolution())
            .Gp(GetBladeInverse())
            .GetBivectorPart();
    }

    /// <summary>
    /// Computes the versor product.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector VersorProduct(XGaFloat64KVector blade)
    {
        return GetBlade()
            .Gp(blade.GradeInvolution())
            .Gp(GetBladeInverse())
            .GetKVectorPart(blade.Grade);
    }


    /// <summary>
    /// Computes the complement.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector Complement(XGaFloat64Vector blade)
    {
        return blade.Lcp(GetBlade());
    }

    /// <summary>
    /// Computes the complement.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector Complement(XGaFloat64Bivector blade)
    {
        return blade.Lcp(GetBlade());
    }

    /// <summary>
    /// Computes the complement.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector Complement(XGaFloat64KVector blade)
    {
        return blade.Lcp(GetBlade());
    }

    /// <summary>
    /// Computes the complement.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <returns>The resulting multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector Complement(XGaFloat64Multivector blade)
    {
        return blade.Lcp(GetBlade());
    }


    
    /// <summary>
    /// Projects the vectors.
    /// </summary>
    /// <param name="vectorsList">The input vectors.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaFloat64Vector> ProjectVectors(params XGaFloat64Vector[] vectorsList)
    {
        return vectorsList.Select(Project);
    }

    /// <summary>
    /// Projects the given operand.
    /// </summary>
    /// <param name="vectorsList">The input vectors.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaFloat64Vector> Project(IEnumerable<XGaFloat64Vector> vectorsList)
    {
        return vectorsList.Select(Project);
    }

}
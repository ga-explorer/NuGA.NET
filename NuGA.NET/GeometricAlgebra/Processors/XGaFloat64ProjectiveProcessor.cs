using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Processors;

/// <summary>
/// A processor creating and operating on projective elements.
/// </summary>
public class XGaFloat64ProjectiveProcessor :
    XGaFloat64Processor
{
    /// <summary>
    /// Gets the shared singleton instance.
    /// </summary>
    public static XGaFloat64ProjectiveProcessor Instance { get; }
        = new XGaFloat64ProjectiveProcessor();


    private XGaFloat64ProjectiveProcessor()
        : base(0, 1)
    {
    }


    /// <summary>
    /// Computes the p GA dual.
    /// </summary>
    /// <param name="kVector">The k-vector.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting k-vector.</returns>
    public XGaFloat64KVector PGaDual(XGaFloat64KVector kVector, int vSpaceDimensions)
    {
        if (kVector.VSpaceDimensions > vSpaceDimensions)
            throw new InvalidCastException();

        var sign = vSpaceDimensions.IsEven() ? 1 : -1;

        var termList =
            kVector.IdScalarPairs.Select(
                term =>
                {
                    var signedBasisBlade = EDual(term.Key, vSpaceDimensions);

                    return new KeyValuePair<IndexSet, double>(
                        signedBasisBlade.Id,
                        term.Value * (sign * signedBasisBlade.Sign)
                    );
                }
            );

        return CreateKVectorComposer(vSpaceDimensions - kVector.Grade)
            .AddTerms(termList)
            .GetKVector();
    }

    /// <summary>
    /// Computes the p GA dual.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting multivector.</returns>
    public XGaFloat64Multivector PGaDual(XGaFloat64Multivector mv, int vSpaceDimensions)
    {
        if (mv.VSpaceDimensions > vSpaceDimensions)
            throw new InvalidCastException();

        var sign = vSpaceDimensions.IsEven() ? 1 : -1;

        var termList =
            mv.IdScalarPairs.Select(
                term =>
                {
                    var signedBasisBlade = EDual(term.Key, vSpaceDimensions);

                    return new KeyValuePair<IndexSet, double>(
                        signedBasisBlade.Id,
                        term.Value * (sign * signedBasisBlade.Sign)
                    );
                }
            );

        return CreateMultivectorComposer()
            .AddTerms(termList)
            .GetMultivector();
    }
}
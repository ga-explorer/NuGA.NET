using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// This interface represents a signed basis blade where a sign can be -1, 0, 1
/// and the basis blade is of arbitrary dimensions
/// </summary>
public interface IXGaSignedBasisBlade :
    IEquatable<IXGaSignedBasisBlade>,
    IXGaElement
{
    /// <summary>
    /// The basis blade identifier (basis vectors set)
    /// </summary>
    IndexSet Id { get; }
    
    /// <summary>
    /// The sign, can only be -1, 0, 1
    /// </summary>
    IntegerSign Sign { get; }

    /// <summary>
    /// Gets a value indicating whether this object is negative.
    /// </summary>
    bool IsNegative { get; }

    /// <summary>
    /// Gets a value indicating whether this object is exactly zero (has no stored terms).
    /// </summary>
    bool IsZero { get; }

    /// <summary>
    /// Gets a value indicating whether this object is positive.
    /// </summary>
    bool IsPositive { get; }
    
    /// <summary>
    /// Gets a value indicating whether this object is non negative.
    /// </summary>
    bool IsNonNegative { get; }

    /// <summary>
    /// Gets a value indicating whether this object is non zero.
    /// </summary>
    bool IsNonZero { get; }
    
    /// <summary>
    /// Gets a value indicating whether this object is non positive.
    /// </summary>
    bool IsNonPositive { get; }
    
    /// <summary>
    /// Gets a value indicating whether this object is scalar.
    /// </summary>
    bool IsScalar { get; }

    /// <summary>
    /// Gets a value indicating whether this object is vector.
    /// </summary>
    bool IsVector { get; }

    /// <summary>
    /// Gets a value indicating whether this object is bivector.
    /// </summary>
    bool IsBivector { get; }

    /// <summary>
    /// The dimensions of the smallest vector space that holds all
    /// basis vector indices in the basis blade
    /// </summary>
    int VSpaceDimensions { get; }

    /// <summary>
    /// The grade of the basis blade
    /// </summary>
    int Grade { get; }

    /// <summary>
    /// The dimensions of the smallest k-vector space that holds the
    /// basis blade
    /// </summary>
    ulong KvSpaceDimensions { get; }
    
    
    /// <summary>
    /// Gets the basis blade.
    /// </summary>
    /// <returns>The basis blade.</returns>
    XGaBasisBlade GetBasisBlade();

    /// <summary>
    /// Computes the signature (product of the basis vector squares: +1, -1 or 0) of the given basis vector or basis blade.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign Signature();

    /// <summary>
    /// Computes the negative sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign NegativeSign();

    /// <summary>
    /// Computes the reverse of the sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ReverseSign();

    /// <summary>
    /// Computes the grade involution sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign GradeInvolutionSign();

    /// <summary>
    /// Computes the clifford conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign CliffordConjugateSign();

    /// <summary>
    /// Computes the Euclidean conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EConjugateSign();

    /// <summary>
    /// Computes the conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ConjugateSign();

    /// <summary>
    /// Computes the times sign.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign TimesSign(IntegerSign sign);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EGpSign(IndexSet basisBlade);

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EGpSign(IXGaSignedBasisBlade basisBlade);

    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign GpSign(IndexSet basisBlade);

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign GpSign(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign OpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign OpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ESpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ESpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign SpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign SpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ELcpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ELcpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign LcpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign LcpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ERcpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ERcpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign RcpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign RcpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EFdpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EFdpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign FdpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign FdpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EHipSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EHipSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign HipSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign HipSign(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EAcpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign EAcpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign AcpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign AcpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ECpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign ECpSign(IXGaSignedBasisBlade basisBlade);
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign CpSign(IndexSet basisBlade);
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    IntegerSign CpSign(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// Shifts the indices.
    /// </summary>
    /// <param name="offset">The offset.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade ShiftIndices(int offset);

    /// <summary>
    /// Computes the negative of this element.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade Negative();

    /// <summary>
    /// Computes the reverse of this element (the order of the basis vectors in every basis blade is reversed: grade k is multiplied by (-1)^(k(k-1)/2)).
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade Reverse();

    /// <summary>
    /// Computes the grade involution of this element (grade k is multiplied by (-1)^k).
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade GradeInvolution();

    /// <summary>
    /// Computes the Clifford conjugate of this element, the composition of the reverse and the grade involution.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade CliffordConjugate();

    /// <summary>
    /// Computes the Euclidean conjugate.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade EConjugate();

    /// <summary>
    /// Computes the conjugate.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade Conjugate();

    /// <summary>
    /// Multiplies this element by a scalar.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    IXGaSignedBasisBlade Times(IntegerSign sign);


    /// <summary>
    /// The Euclidean geometric product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean geometric product.</returns>
    IXGaSignedBasisBlade EGp(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean geometric product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean geometric product.</returns>
    IXGaSignedBasisBlade EGp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The geometric product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The geometric product.</returns>
    IXGaSignedBasisBlade Gp(IndexSet basisBlade);
    
    /// <summary>
    /// The geometric product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The geometric product.</returns>
    IXGaSignedBasisBlade Gp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The outer product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The outer (wedge) product.</returns>
    IXGaSignedBasisBlade Op(IndexSet basisBlade);
    
    /// <summary>
    /// The outer product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The outer (wedge) product.</returns>
    IXGaSignedBasisBlade Op(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Euclidean scalar product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean scalar product.</returns>
    IXGaSignedBasisBlade ESp(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean scalar product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean scalar product.</returns>
    IXGaSignedBasisBlade ESp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The scalar product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The scalar product.</returns>
    IXGaSignedBasisBlade Sp(IndexSet basisBlade);
    
    /// <summary>
    /// The scalar product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The scalar product.</returns>
    IXGaSignedBasisBlade Sp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Euclidean left-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean left contraction.</returns>
    IXGaSignedBasisBlade ELcp(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean left-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean left contraction.</returns>
    IXGaSignedBasisBlade ELcp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The left-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The left contraction.</returns>
    IXGaSignedBasisBlade Lcp(IndexSet basisBlade);
    
    /// <summary>
    /// The left-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The left contraction.</returns>
    IXGaSignedBasisBlade Lcp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Euclidean right-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean right contraction.</returns>
    IXGaSignedBasisBlade ERcp(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean right-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean right contraction.</returns>
    IXGaSignedBasisBlade ERcp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The right-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The right contraction.</returns>
    IXGaSignedBasisBlade Rcp(IndexSet basisBlade);
    
    /// <summary>
    /// The right-contraction product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The right contraction.</returns>
    IXGaSignedBasisBlade Rcp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Euclidean fat-dot product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean fat-dot product.</returns>
    IXGaSignedBasisBlade EFdp(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean fat-dot product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean fat-dot product.</returns>
    IXGaSignedBasisBlade EFdp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The fat-dot product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The fat-dot product.</returns>
    IXGaSignedBasisBlade Fdp(IndexSet basisBlade);
    
    /// <summary>
    /// The fat-dot product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The fat-dot product.</returns>
    IXGaSignedBasisBlade Fdp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Euclidean Hestenes inner product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean Hestenes inner product.</returns>
    IXGaSignedBasisBlade EHip(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean Hestenes inner product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean Hestenes inner product.</returns>
    IXGaSignedBasisBlade EHip(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Hestenes inner product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Hestenes inner product.</returns>
    IXGaSignedBasisBlade Hip(IndexSet basisBlade);
    
    /// <summary>
    /// The Hestenes inner product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Hestenes inner product.</returns>
    IXGaSignedBasisBlade Hip(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Euclidean anti-commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean anti-commutator product.</returns>
    IXGaSignedBasisBlade EAcp(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean anti-commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean anti-commutator product.</returns>
    IXGaSignedBasisBlade EAcp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The anti-commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The anti-commutator product.</returns>
    IXGaSignedBasisBlade Acp(IndexSet basisBlade);
    
    /// <summary>
    /// The anti-commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The anti-commutator product.</returns>
    IXGaSignedBasisBlade Acp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The Euclidean commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean commutator product.</returns>
    IXGaSignedBasisBlade ECp(IndexSet basisBlade);
    
    /// <summary>
    /// The Euclidean commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean commutator product.</returns>
    IXGaSignedBasisBlade ECp(IXGaSignedBasisBlade basisBlade);


    /// <summary>
    /// The commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The commutator product.</returns>
    IXGaSignedBasisBlade Cp(IndexSet basisBlade);
    
    /// <summary>
    /// The commutator product
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The commutator product.</returns>
    IXGaSignedBasisBlade Cp(IXGaSignedBasisBlade basisBlade);
}
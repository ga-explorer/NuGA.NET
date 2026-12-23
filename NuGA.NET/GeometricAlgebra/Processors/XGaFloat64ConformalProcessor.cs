using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Spaces.Conformal;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using XGaFloat64KVector = NuGA.NET.GeometricAlgebra.Multivectors.XGaFloat64KVector;
using XGaFloat64Vector = NuGA.NET.GeometricAlgebra.Multivectors.XGaFloat64Vector;

namespace NuGA.NET.GeometricAlgebra.Processors;

/// <summary>
/// https://en.wikipedia.org/wiki/Conformal_geometric_algebra
/// </summary>
public class XGaFloat64ConformalProcessor :
    XGaFloat64Processor
{
    /// <summary>
    /// Gets the shared singleton instance.
    /// </summary>
    public static XGaFloat64ConformalProcessor Instance { get; }
        = new XGaFloat64ConformalProcessor();


    /// <summary>
    /// Gets the negative basis vector.
    /// </summary>
    public XGaFloat64Vector En { get; }

    /// <summary>
    /// Gets the positive basis vector.
    /// </summary>
    public XGaFloat64Vector Ep { get; }
    
    /// <summary>
    /// Gets the origin vector.
    /// </summary>
    public XGaFloat64Vector Eo { get; }

    /// <summary>
    /// Gets the infinity vector.
    /// </summary>
    public XGaFloat64Vector Ei { get; }
    
    /// <summary>
    /// Gets the musical automorphism.
    /// </summary>
    public XGaFloat64MusicalAutomorphism MusicalAutomorphism 
        => XGaFloat64MusicalAutomorphism.Instance;
    

    private XGaFloat64ConformalProcessor()
        : base(1, 0)
    {
        En = CreateVectorComposer()
            .SetVectorTerm(0, 1)
            .GetVector();
        
        Ep = CreateVectorComposer()
            .SetVectorTerm(1, 1)
            .GetVector();

        Eo = CreateVectorComposer()
            .SetVectorTerm(0, 0.5d)
            .SetVectorTerm(1, 0.5d)
            .GetVector();

        Ei = CreateVectorComposer()
            .SetVectorTerm(0, 1d)
            .SetVectorTerm(1, -1d)
            .GetVector();
    }


    /// <summary>
    /// Determines whether this object is valid h GA point.
    /// </summary>
    /// <param name="hgaPoint">The HGA point.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValidHGaPoint(XGaFloat64Vector hgaPoint)
    {
        var sn = hgaPoint[0];
        var sp = hgaPoint[1];

        return sn.IsNearEqual(sp);
    }
    
    /// <summary>
    /// Determines whether this object is valid p GA point.
    /// </summary>
    /// <param name="pgaPoint">The PGA point.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValidPGaPoint(XGaFloat64KVector pgaPoint, int vSpaceDimensions)
    {
        var hgaPoint = 
            PGaDual(pgaPoint, vSpaceDimensions);

        return hgaPoint.Grade == 1 && 
               IsValidHGaPoint(
                   hgaPoint.GetVectorPart()
                );
    }

    /// <summary>
    /// Determines whether this object is valid IPNS point.
    /// </summary>
    /// <param name="ipnsPoint">The IPNS point.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValidIpnsPoint(XGaFloat64Vector ipnsPoint)
    {
        // A point is a null vector with a non-zero weight
        var scale = ipnsPoint.EMagnitudeSquared();
        var weight = ipnsPoint[0] + ipnsPoint[1];

        return weight * weight > Float64Utils.MachineEpsilon * Float64Utils.MachineEpsilon * scale &&
               Math.Abs(ipnsPoint.SpSquared()) <= Float64Utils.DefaultTolerance * scale;
    }

    
    /// <summary>
    /// Computes the p GA dual.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector PGaDual(XGaFloat64KVector mv, int vSpaceDimensions)
    {
        //Debug.Assert(
        //    IsValidPGaElement(mv)
        //);

        var icInv = 
            PseudoScalarInverse(vSpaceDimensions);

        return MusicalAutomorphism.OmMap(
            mv.Op(Ei).Lcp(icInv)
            // Also can be mv.Op(Ei).Lcp(Ic)
        );
    }

    /// <summary>
    /// Computes the p GA dual.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector PGaDual(XGaFloat64Multivector mv, int vSpaceDimensions)
    {
        //Debug.Assert(
        //    IsValidPGaElement(mv)
        //);

        var icInv = 
            PseudoScalarInverse(vSpaceDimensions);

        return MusicalAutomorphism.OmMap(
            mv.Op(Ei).Lcp(icInv)
            // Also can be mv.Op(Ei).Lcp(Ic)
        );
    }


    /// <summary>
    /// Encodes the e GA vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeEGaVector(double x, double y)
    {
        return CreateVectorComposer()
            .SetVectorTerm(2, x)
            .SetVectorTerm(3, y)
            .GetVector();
    }
    
    /// <summary>
    /// Encodes the e GA vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeEGaVector(double x, double y, double z)
    {
        return CreateVectorComposer()
            .SetVectorTerm(2, x)
            .SetVectorTerm(3, y)
            .SetVectorTerm(4, z)
            .GetVector();
    }
    
    /// <summary>
    /// Encodes the e GA vector.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeEGaVector(LinFloat64Vector2D egaVector)
    {
        return CreateVectorComposer()
            .SetVectorTerm(2, egaVector.X)
            .SetVectorTerm(3, egaVector.Y)
            .GetVector();
    }
    
    /// <summary>
    /// Encodes the e GA vector.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeEGaVector(LinFloat64Vector3D egaVector)
    {
        return CreateVectorComposer()
            .SetVectorTerm(2, egaVector.X)
            .SetVectorTerm(3, egaVector.Y)
            .SetVectorTerm(4, egaVector.Z)
            .GetVector();
    }


    /// <summary>
    /// Encodes the h GA point.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeHGaPoint(double x, double y)
    {
        return CreateVectorComposer()
            .SetVectorTerm(0, 0.5)
            .SetVectorTerm(1, 0.5)
            .SetVectorTerm(2, x)
            .SetVectorTerm(3, y)
            .GetVector();
    }
    
    /// <summary>
    /// Encodes the h GA point.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeHGaPoint(double x, double y, double z)
    {
        return CreateVectorComposer()
            .SetVectorTerm(0, 0.5)
            .SetVectorTerm(1, 0.5)
            .SetVectorTerm(2, x)
            .SetVectorTerm(3, y)
            .SetVectorTerm(4, z)
            .GetVector();
    }
    
    /// <summary>
    /// Encodes the h GA point.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeHGaPoint(LinFloat64Vector2D egaVector)
    {
        return CreateVectorComposer()
            .SetVectorTerm(0, 0.5)
            .SetVectorTerm(1, 0.5)
            .SetVectorTerm(2, egaVector.X)
            .SetVectorTerm(3, egaVector.Y)
            .GetVector();
    }

    /// <summary>
    /// Encodes the h GA point.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeHGaPoint(LinFloat64Vector3D egaVector)
    {
        return CreateVectorComposer()
            .SetVectorTerm(0, 0.5)
            .SetVectorTerm(1, 0.5)
            .SetVectorTerm(2, egaVector.X)
            .SetVectorTerm(3, egaVector.Y)
            .SetVectorTerm(4, egaVector.Z)
            .GetVector();
    }


    /// <summary>
    /// Encodes the p GA point.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector EncodePGaPoint(double x, double y)
    {
        return PGaDual(
            EncodeHGaPoint(x, y), 
            4
        );
    }
    
    /// <summary>
    /// Encodes the p GA point.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector EncodePGaPoint(double x, double y, double z)
    {
        return PGaDual(
            EncodeHGaPoint(x, y, z), 
            5
        );
    }

    /// <summary>
    /// Encodes the p GA point.
    /// </summary>
    /// <param name="egaPoint">The Euclidean GA point.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector EncodePGaPoint(LinFloat64Vector2D egaPoint)
    {
        return PGaDual(
            EncodeHGaPoint(egaPoint), 
            4
        );
    }
    
    /// <summary>
    /// Encodes the p GA point.
    /// </summary>
    /// <param name="egaPoint">The Euclidean GA point.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector EncodePGaPoint(LinFloat64Vector3D egaPoint)
    {
        return PGaDual(
            EncodeHGaPoint(egaPoint), 
            5
        );
    }

    
    /// <summary>
    /// Encodes the IPNS point.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeIpnsPoint(double x, double y)
    {
        var x2 = x * x + y * y;
        var sn = 0.5 * (1 + x2);
        var sp = 0.5 * (1 - x2);

        return CreateVectorComposer()
            .SetVectorTerm(0, sn)
            .SetVectorTerm(1, sp)
            .SetVectorTerm(2, x)
            .SetVectorTerm(3, y)
            .GetVector();
    }

    /// <summary>
    /// Encodes the IPNS point.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeIpnsPoint(double x, double y, double z)
    {
        var x2 = x * x + y * y + z * z;
        var sn = 0.5 * (1 + x2);
        var sp = 0.5 * (1 - x2);

        return CreateVectorComposer()
            .SetVectorTerm(0, sn)
            .SetVectorTerm(1, sp)
            .SetVectorTerm(2, x)
            .SetVectorTerm(3, y)
            .SetVectorTerm(4, z)
            .GetVector();
    }
    
    /// <summary>
    /// Encodes the IPNS point.
    /// </summary>
    /// <param name="egaPoint">The Euclidean GA point.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeIpnsPoint(LinFloat64Vector2D egaPoint)
    {
        var x2 = LinFloat64Vector2DUtils.L2NormSquared(egaPoint);
        var sn = 0.5 * (1 + x2);
        var sp = 0.5 * (1 - x2);

        return CreateVectorComposer()
            .SetVectorTerm(0, sn)
            .SetVectorTerm(1, sp)
            .SetVectorTerm(2, egaPoint.X)
            .SetVectorTerm(3, egaPoint.Y)
            .GetVector();
    }

    /// <summary>
    /// Encodes the IPNS point.
    /// </summary>
    /// <param name="egaPoint">The Euclidean GA point.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector EncodeIpnsPoint(LinFloat64Vector3D egaPoint)
    {
        var x2 = LinFloat64Vector3DUtils.L2NormSquared(egaPoint);
        var sn = 0.5 * (1 + x2);
        var sp = 0.5 * (1 - x2);
        
        return CreateVectorComposer()
            .SetVectorTerm(0, sn)
            .SetVectorTerm(1, sp)
            .SetVectorTerm(2, egaPoint.X)
            .SetVectorTerm(3, egaPoint.Y)
            .SetVectorTerm(4, egaPoint.Z)
            .GetVector();
    }

    
    /// <summary>
    /// Decodes the e GA vector as vector 2D.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting linear vector 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D DecodeEGaVectorAsVector2D(XGaFloat64Vector egaVector)
    {
        return LinFloat64Vector2D.Create(
            egaVector[2],
            egaVector[3]
        );
    }
    
    /// <summary>
    /// Decodes the e GA vector as vector 2D.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The resulting linear vector 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D DecodeEGaVectorAsVector2D(XGaFloat64Vector egaVector, double scalingFactor)
    {
        return LinFloat64Vector2D.Create(
            egaVector[2] * scalingFactor,
            egaVector[3] * scalingFactor
        );
    }

    /// <summary>
    /// Decodes the e GA vector as vector 3D.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting linear vector 3D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DecodeEGaVectorAsVector3D(XGaFloat64Vector egaVector)
    {
        return LinFloat64Vector3D.Create(
            egaVector[2],
            egaVector[3],
            egaVector[4]
        );
    }
    
    /// <summary>
    /// Decodes the e GA vector as vector 3D.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The resulting linear vector 3D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DecodeEGaVectorAsVector3D(XGaFloat64Vector egaVector, double scalingFactor)
    {
        return LinFloat64Vector3D.Create(
            egaVector[2] * scalingFactor,
            egaVector[3] * scalingFactor,
            egaVector[4] * scalingFactor
        );
    }
    
    /// <summary>
    /// Decodes the e GA vector as vector.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting linear vector.</returns>
    public LinFloat64Vector DecodeEGaVectorAsVector(XGaFloat64Vector egaVector)
    {
        var composer = LinFloat64VectorComposer.Create();

        foreach (var (id, scalar) in egaVector.IdScalarPairs)
        {
            var index = id.FirstIndex;

            if (index is 0 or 1) continue;

            composer.SetTerm(
                index - 2, 
                scalar
            );
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Decodes the e GA vector as vector.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The resulting linear vector.</returns>
    public LinFloat64Vector DecodeEGaVectorAsVector(XGaFloat64Vector egaVector, double scalingFactor)
    {
        var composer = LinFloat64VectorComposer.Create();

        foreach (var (id, scalar) in egaVector.IdScalarPairs)
        {
            var index = id.FirstIndex;

            if (index is 0 or 1) continue;

            composer.SetTerm(
                index - 2, 
                scalar * scalingFactor
            );
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Decodes the e GA vector.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <returns>The resulting vector.</returns>
    public XGaFloat64Vector DecodeEGaVector(XGaFloat64Vector egaVector)
    {
        var composer = XGaFloat64EuclideanProcessor.Instance.CreateVectorComposer();

        foreach (var (id, scalar) in egaVector.IdScalarPairs)
        {
            var index = id.FirstIndex;

            if (index is 0 or 1) continue;

            composer.SetTerm(
                (index - 2).ToUnitIndexSet(), 
                scalar
            );
        }

        return composer.GetVector();
    }
    
    /// <summary>
    /// Decodes the e GA vector.
    /// </summary>
    /// <param name="egaVector">The Euclidean GA vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The resulting vector.</returns>
    public XGaFloat64Vector DecodeEGaVector(XGaFloat64Vector egaVector, double scalingFactor)
    {
        var composer = XGaFloat64EuclideanProcessor.Instance.CreateVectorComposer();

        foreach (var (id, scalar) in egaVector.IdScalarPairs)
        {
            var index = id.FirstIndex;

            if (index is 0 or 1) continue;

            composer.SetTerm(
            (index - 2).ToUnitIndexSet(), 
                scalar * scalingFactor
            );
        }

        return composer.GetVector();
    }

    
    /// <summary>
    /// Decodes the h GA point as vector 2D.
    /// </summary>
    /// <param name="hgaPoint">The HGA point.</param>
    /// <returns>The resulting linear vector 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D DecodeHGaPointAsVector2D(XGaFloat64Vector hgaPoint)
    {
        Debug.Assert(IsValidHGaPoint(hgaPoint));

        return DecodeEGaVectorAsVector2D(
            hgaPoint, 
            1d / (hgaPoint[0] + hgaPoint[1])
        );
    }

    /// <summary>
    /// Decodes the h GA point as vector 3D.
    /// </summary>
    /// <param name="hgaPoint">The HGA point.</param>
    /// <returns>The resulting linear vector 3D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DecodeHGaPointAsVector3D(XGaFloat64Vector hgaPoint)
    {
        Debug.Assert(IsValidHGaPoint(hgaPoint));

        return DecodeEGaVectorAsVector3D(
            hgaPoint, 
            1d / (hgaPoint[0] + hgaPoint[1])
        );
    }
    
    /// <summary>
    /// Decodes the h GA point.
    /// </summary>
    /// <param name="hgaPoint">The HGA point.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector DecodeHGaPoint(XGaFloat64Vector hgaPoint)
    {
        Debug.Assert(IsValidHGaPoint(hgaPoint));

        return DecodeEGaVector(
            hgaPoint, 
            1d / (hgaPoint[0] + hgaPoint[1])
        );
    }

    
    /// <summary>
    /// Decodes the p GA point as vector 2D.
    /// </summary>
    /// <param name="pgaPoint">The PGA point.</param>
    /// <returns>The resulting linear vector 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D DecodePGaPointAsVector2D(XGaFloat64KVector pgaPoint)
    {
        if (pgaPoint.Grade != 2)
            throw new InvalidOperationException();

        var hgaPoint = 
            PGaDual(pgaPoint, 4).GetVectorPart();

        return DecodeHGaPointAsVector2D(hgaPoint);
    }
    
    /// <summary>
    /// Decodes the p GA point as vector 3D.
    /// </summary>
    /// <param name="pgaPoint">The PGA point.</param>
    /// <returns>The resulting linear vector 3D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DecodePGaPointAsVector3D(XGaFloat64KVector pgaPoint)
    {
        if (pgaPoint.Grade != 3)
            throw new InvalidOperationException();

        var hgaPoint = 
            PGaDual(pgaPoint, 5).GetVectorPart();
        
        return DecodeHGaPointAsVector3D(hgaPoint);
    }
    
    /// <summary>
    /// Decodes the p GA point.
    /// </summary>
    /// <param name="pgaPoint">The PGA point.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector DecodePGaPoint(XGaFloat64KVector pgaPoint, int vSpaceDimensions)
    {
        if (pgaPoint.Grade != vSpaceDimensions - 2)
            throw new InvalidOperationException();

        var hgaPoint = 
            PGaDual(pgaPoint, vSpaceDimensions).GetVectorPart();
        
        return DecodeHGaPoint(hgaPoint);
    }

    
    /// <summary>
    /// Decodes the IPNS point as vector 2D.
    /// </summary>
    /// <param name="ipnsPoint">The IPNS point.</param>
    /// <returns>The resulting linear vector 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D DecodeIpnsPointAsVector2D(XGaFloat64Vector ipnsPoint)
    {
        Debug.Assert(IsValidIpnsPoint(ipnsPoint));

        return DecodeEGaVectorAsVector2D(
            ipnsPoint, 
            1d / (ipnsPoint[0] + ipnsPoint[1])
        );
    }

    /// <summary>
    /// Decodes the IPNS point as vector 3D.
    /// </summary>
    /// <param name="ipnsPoint">The IPNS point.</param>
    /// <returns>The resulting linear vector 3D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DecodeIpnsPointAsVector3D(XGaFloat64Vector ipnsPoint)
    {
        Debug.Assert(IsValidIpnsPoint(ipnsPoint));

        return DecodeEGaVectorAsVector3D(
            ipnsPoint, 
            1d / (ipnsPoint[0] + ipnsPoint[1])
        );
    }
    
    /// <summary>
    /// Decodes the IPNS point.
    /// </summary>
    /// <param name="ipnsPoint">The IPNS point.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector DecodeIpnsPoint(XGaFloat64Vector ipnsPoint)
    {
        Debug.Assert(IsValidIpnsPoint(ipnsPoint));

        return DecodeEGaVector(
            ipnsPoint, 
            1d / (ipnsPoint[0] + ipnsPoint[1])
        );
    }


    /// <summary>
    /// Computes the p GA rp.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting k-vector.</returns>
    public XGaFloat64KVector PGaRp(XGaFloat64KVector mv1, XGaFloat64KVector mv2, int vSpaceDimensions)
    {
        var icInv = 
            PseudoScalarInverse(vSpaceDimensions);

        var mv1Dual = MusicalAutomorphism.OmMap(
            mv1.Op(Ei).Lcp(icInv)
        );
        
        var mv2Dual = MusicalAutomorphism.OmMap(
            mv2.Op(Ei).Lcp(icInv)
        );

        return MusicalAutomorphism.OmMap(
            mv1Dual.Op(mv2Dual).Op(Ei).Lcp(icInv)
        );
    }

    /// <summary>
    /// Computes the p GA rp.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting multivector.</returns>
    public XGaFloat64Multivector PGaRp(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, int vSpaceDimensions)
    {
        var icInv = 
            PseudoScalarInverse(vSpaceDimensions);

        var mv1Dual = MusicalAutomorphism.OmMap(
            mv1.Op(Ei).Lcp(icInv)
        );
        
        var mv2Dual = MusicalAutomorphism.OmMap(
            mv2.Op(Ei).Lcp(icInv)
        );

        return MusicalAutomorphism.OmMap(
            (XGaFloat64KVector)mv1Dual.Op(mv2Dual).Op(Ei).Lcp(icInv)
        );
    }


    /// <summary>
    /// Creates the space.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The space.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ConformalSpace CreateSpace(int vSpaceDimensions)
    {
        return new XGaFloat64ConformalSpace(vSpaceDimensions);
    }

}
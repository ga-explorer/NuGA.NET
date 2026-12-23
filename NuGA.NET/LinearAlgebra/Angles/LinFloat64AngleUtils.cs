using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Random;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Angles;

/// <summary>
/// Extension and helper methods for angle values.
/// </summary>
public static class LinFloat64AngleUtils
{
    /// <summary>
    /// Converts the degrees to radians.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double DegreesToRadians(this int angleInDegrees)
    {
        return angleInDegrees * LinFloat64AngleExtensions.DegreeToRadianFactor;
    }
    
    /// <summary>
    /// Converts the degrees to radians.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double DegreesToRadians(this uint angleInDegrees)
    {
        return angleInDegrees * LinFloat64AngleExtensions.DegreeToRadianFactor;
    }
    
    /// <summary>
    /// Converts the degrees to radians.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double DegreesToRadians(this long angleInDegrees)
    {
        return angleInDegrees * LinFloat64AngleExtensions.DegreeToRadianFactor;
    }
    
    /// <summary>
    /// Converts the degrees to radians.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double DegreesToRadians(this ulong angleInDegrees)
    {
        return angleInDegrees * LinFloat64AngleExtensions.DegreeToRadianFactor;
    }

    /// <summary>
    /// Converts the degrees to radians.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double DegreesToRadians(this float angleInDegrees)
    {
        return angleInDegrees * LinFloat64AngleExtensions.DegreeToRadianFactor;
    }

    /// <summary>
    /// Converts the degrees to radians.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double DegreesToRadians(this double angleInDegrees)
    {
        return angleInDegrees * LinFloat64AngleExtensions.DegreeToRadianFactor;
    }

    /// <summary>
    /// Converts the radians to degrees.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double RadiansToDegrees(this float angle)
    {
        return angle * LinFloat64AngleExtensions.RadianToDegreeFactor;
    }

    /// <summary>
    /// Converts the radians to degrees.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double RadiansToDegrees(this double angle)
    {
        return angle * LinFloat64AngleExtensions.RadianToDegreeFactor;
    }

    
    /// <summary>
    /// Converts the cos to radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <param name="isSinPositive">The is sin positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToRadiansSin(this double cosAngle, bool isSinPositive = true)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        // Half-angle identity sin(t) = sqrt(1 - cos t) * sqrt(1 + cos t).
        // Unlike sqrt(1 - cos^2) this keeps the relative precision of the
        // sine for angles near 0 and near pi, where 1 - cos^2 suffers
        // catastrophic cancellation and rounds to zero.
        var sinAngle =
            Math.Sqrt(Math.Max(0d, 1d - cosAngle)) *
            Math.Sqrt(Math.Max(0d, 1d + cosAngle));

        return isSinPositive ? sinAngle : -sinAngle;
    }

    /// <summary>
    /// Converts the cos to radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <param name="isSinPositive">The is sin positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToRadiansTan(this double cosAngle, bool isSinPositive = true)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);
        
        var sinAngle = cosAngle.CosToRadiansSin();
        if (!isSinPositive) sinAngle = -sinAngle;
        return sinAngle / cosAngle;
    }


    /// <summary>
    /// Converts the cos to half radians cos.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToHalfRadiansCos(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return Math.Sqrt((1 + cosAngle) / 2);
    }

    /// <summary>
    /// Converts the cos to half radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToHalfRadiansSin(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return Math.Sqrt((1 - cosAngle) / 2);
    }

    /// <summary>
    /// Converts the cos to half radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToHalfRadiansTan(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return Math.Sqrt((1 - cosAngle) / (1 + cosAngle));
    }

    /// <summary>
    /// Converts the cos to half radians cos sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> CosToHalfRadiansCosSin(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return new Pair<double>(
            Math.Sqrt((1 + cosAngle) / 2),
            Math.Sqrt((1 - cosAngle) / 2)
        );
    }


    /// <summary>
    /// Converts the cos to double radians cos.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToDoubleRadiansCos(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return 2 * cosAngle * cosAngle - 1;
    }

    /// <summary>
    /// Converts the cos to double radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <param name="isSinPositive">The is sin positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToDoubleRadiansSin(this double cosAngle, bool isSinPositive = true)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);
        
        var sinAngle = cosAngle.CosToRadiansSin();
        if (!isSinPositive) sinAngle = -sinAngle;
        return 2d * cosAngle * sinAngle;
    }

    /// <summary>
    /// Converts the cos to double radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <param name="isSinPositive">The is sin positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToDoubleRadiansTan(this double cosAngle, bool isSinPositive = true)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);
        
        var sinAngle = cosAngle.CosToRadiansSin();
        if (!isSinPositive) sinAngle = -sinAngle;
        
        var cosDoubleRadians = 2d * cosAngle * cosAngle - 1d;
        var sinDoubleRadians = 2d * cosAngle * sinAngle;

        return sinDoubleRadians / cosDoubleRadians;
    }

    /// <summary>
    /// Converts the cos to double radians cos sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <param name="isSinPositive">The is sin positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> CosToDoubleRadiansCosSin(this double cosAngle, bool isSinPositive = true)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);
        
        var sinAngle = cosAngle.CosToRadiansSin();
        if (!isSinPositive) sinAngle = -sinAngle;

        var cosDoubleRadians = 2d * cosAngle * cosAngle - 1d;
        var sinDoubleRadians = 2d * cosAngle * sinAngle;

        return new Pair<double>(cosDoubleRadians, sinDoubleRadians);
    }


    /// <summary>
    /// Converts the cos to triple radians cos.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToTripleRadiansCos(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return (4 * cosAngle * cosAngle - 3) * cosAngle;
    }

    /// <summary>
    /// Converts the cos to triple radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToTripleRadiansSin(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return cosAngle.CosToRadiansSin().SinToTripleRadiansSin();
    }

    /// <summary>
    /// Converts the cos to triple radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToTripleRadiansTan(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return cosAngle.CosToTripleRadiansSin() / 
               cosAngle.CosToTripleRadiansCos();
    }

    /// <summary>
    /// Converts the cos to triple radians cos sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> CosToTripleRadiansCosSin(this double cosAngle)
    {
        Debug.Assert(cosAngle is >= -1 and <= 1);

        return new Pair<double>(
            cosAngle.CosToTripleRadiansCos(), 
            cosAngle.CosToTripleRadiansSin()
        );
    }


    /// <summary>
    /// Converts the sin to radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <param name="isCosPositive">The is cos positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToRadiansCos(this double sinAngle, bool isCosPositive = true)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);
        
        var cosAngle = sinAngle.CosToRadiansSin();
        return isCosPositive ? cosAngle : -cosAngle;
    }

    /// <summary>
    /// Converts the sin to radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <param name="isCosPositive">The is cos positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToRadiansTan(this double sinAngle, bool isCosPositive = true)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);
        
        var cosAngle = sinAngle.CosToRadiansSin();
        if (!isCosPositive) cosAngle = -cosAngle;
        return sinAngle / cosAngle;
    }


    /// <summary>
    /// Converts the sin to half radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToHalfRadiansCos(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        return sinAngle.SinToRadiansCos().CosToHalfRadiansCos();
    }

    /// <summary>
    /// Converts the sin to half radians sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToHalfRadiansSin(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        // sin(t/2) = |sin(t)| / (2 cos(t/2)) does not cancel for small angles
        return Math.Abs(sinAngle) / (2d * sinAngle.SinToHalfRadiansCos());
    }

    /// <summary>
    /// Converts the sin to half radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToHalfRadiansTan(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        // tan(t/2) = |sin(t)| / (1 + cos(t)) does not cancel for small angles
        return Math.Abs(sinAngle) / (1d + sinAngle.SinToRadiansCos());
    }

    /// <summary>
    /// Converts the sin to half radians cos sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> SinToHalfRadiansCosSin(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        var cosValue = sinAngle.SinToHalfRadiansCos();

        return new Pair<double>(cosValue, Math.Abs(sinAngle) / (2d * cosValue));
    }


    /// <summary>
    /// Converts the sin to double radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToDoubleRadiansCos(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        return 1 - 2 * sinAngle * sinAngle;
    }

    /// <summary>
    /// Converts the sin to double radians sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <param name="isCosPositive">The is cos positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToDoubleRadiansSin(this double sinAngle, bool isCosPositive = true)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);
        
        var cosAngle = sinAngle.CosToRadiansSin();
        if (!isCosPositive) cosAngle = -cosAngle;
        return 2d * sinAngle * cosAngle;
    }

    /// <summary>
    /// Converts the sin to double radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <param name="isCosPositive">The is cos positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToDoubleRadiansTan(this double sinAngle, bool isCosPositive = true)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);
        
        var cosAngle = sinAngle.CosToRadiansSin();
        if (!isCosPositive) cosAngle = -cosAngle;

        var cosDoubleRadians = 1d - 2d * sinAngle * sinAngle;
        var sinDoubleRadians = 2d * sinAngle * cosAngle;

        return sinDoubleRadians / cosDoubleRadians;
    }

    /// <summary>
    /// Converts the sin to double radians cos sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <param name="isCosPositive">The is cos positive.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> SinToDoubleRadiansCosSin(this double sinAngle, bool isCosPositive = true)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);
        
        var cosAngle = sinAngle.CosToRadiansSin();
        if (!isCosPositive) cosAngle = -cosAngle;

        var cosDoubleRadians = 1d - 2d * sinAngle * sinAngle;
        var sinDoubleRadians = 2d * sinAngle * cosAngle;

        return new Pair<double>(cosDoubleRadians, sinDoubleRadians);
    }


    /// <summary>
    /// Converts the sin to triple radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToTripleRadiansCos(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        return sinAngle.SinToRadiansCos().CosToTripleRadiansCos();
    }

    /// <summary>
    /// Converts the sin to triple radians sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToTripleRadiansSin(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        return (3 - 4 * sinAngle * sinAngle) * sinAngle;
    }

    /// <summary>
    /// Converts the sin to triple radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToTripleRadiansTan(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        return sinAngle.SinToTripleRadiansSin() / 
               sinAngle.SinToTripleRadiansCos();
    }

    /// <summary>
    /// Converts the sin to triple radians cos sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> SinToTripleRadiansCosSin(this double sinAngle)
    {
        Debug.Assert(sinAngle is >= -1 and <= 1);

        return new Pair<double>(
            sinAngle.SinToTripleRadiansCos(), 
            sinAngle.SinToTripleRadiansSin()
        );
    }

    
    /// <summary>
    /// Converts the tan to radians cos.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToRadiansCos(this double angleTan)
    {
        return angleTan.TanToRadiansCosSin().Item1;
    }

    /// <summary>
    /// Converts the tan to radians sin.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToRadiansSin(this double angleTan)
    {
        return angleTan.TanToRadiansCosSin().Item2;
    }

    /// <summary>
    /// Converts the tan to radians cos sin.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> TanToRadiansCosSin(this double angleTan)
    {
        // For the principal branch [-pi/2, pi/2], Cosine is never negative.
        // For large tangents use the cotangent, so that the square cannot overflow
        if (Math.Abs(angleTan) <= 1d)
        {
            var cosValue = 1d / Math.Sqrt(1d + angleTan * angleTan);

            return new Pair<double>(cosValue, angleTan * cosValue);
        }

        var cot = 1d / angleTan;
        var sinValue = Math.Sign(angleTan) / Math.Sqrt(1d + cot * cot);

        return new Pair<double>(cot * sinValue, sinValue);
    }

    
    /// <summary>
    /// Converts the tan squared to radians cos.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanSquaredToRadiansCos(this double angleTanSquared)
    {
        return 1 / Math.Sqrt(1 + angleTanSquared);
    }

    /// <summary>
    /// Converts the tan squared to radians sin.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanSquaredToRadiansSin(this double angleTanSquared)
    {
        // Dividing by a large value first avoids infinity / infinity
        return angleTanSquared <= 1d
            ? Math.Sqrt(angleTanSquared / (1 + angleTanSquared))
            : 1 / Math.Sqrt(1 + 1 / angleTanSquared);
    }

    /// <summary>
    /// Converts the tan squared to radians cos sin.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> TanSquaredToRadiansCosSin(this double angleTanSquared)
    {
        return new Pair<double>(
            angleTanSquared.TanSquaredToRadiansCos(),
            angleTanSquared.TanSquaredToRadiansSin()
        );
    }
    
    
    /// <summary>
    /// Converts the tan to double radians cos.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToDoubleRadiansCos(this double angleTan)
    {
        return angleTan.TanToDoubleRadiansCosSin().Item1;
    }

    /// <summary>
    /// Converts the tan to double radians sin.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToDoubleRadiansSin(this double angleTan)
    {
        return angleTan.TanToDoubleRadiansCosSin().Item2;
    }
    
    /// <summary>
    /// Converts the tan to double radians tan.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToDoubleRadiansTan(this double angleTan)
    {
        if (Math.Abs(angleTan) <= 1d)
            return 2 * angleTan / ((1 - angleTan) * (1 + angleTan));

        // Use the cotangent of large values, whose squares can overflow
        var cot = 1d / angleTan;

        return -2 * cot / ((1 - cot) * (1 + cot));
    }

    /// <summary>
    /// Converts the tan to double radians cos sin.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> TanToDoubleRadiansCosSin(this double angleTan)
    {
        if (Math.Abs(angleTan) <= 1d)
        {
            var scale = 1 / (1 + angleTan * angleTan);

            return new Pair<double>(
                (1 - angleTan) * (1 + angleTan) * scale,
                2 * angleTan * scale
            );
        }

        // Use the cotangent of large values, whose squares can overflow
        var cot = 1d / angleTan;
        var cotScale = 1 / (1 + cot * cot);

        return new Pair<double>(
            (cot - 1) * (cot + 1) * cotScale,
            2 * cot * cotScale
        );
    }


    /// <summary>
    /// Converts the cos to radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToRadiansSin(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToRadiansSin();
    }
    
    /// <summary>
    /// Converts the cos to radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToRadiansTan(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToRadiansTan();
    }

    
    /// <summary>
    /// Converts the cos to half radians cos.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToHalfRadiansCos(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToHalfRadiansCos();
    }
    
    /// <summary>
    /// Converts the cos to half radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToHalfRadiansSin(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToHalfRadiansSin();
    }
    
    /// <summary>
    /// Converts the cos to half radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToHalfRadiansTan(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToHalfRadiansTan();
    }

    /// <summary>
    /// Converts the cos to half radians cos sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D CosToHalfRadiansCosSin(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToHalfRadiansCosSin().ToLinVector2D();
    }
    

    /// <summary>
    /// Converts the cos to double radians cos.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToDoubleRadiansCos(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToDoubleRadiansCos();
    }
    
    /// <summary>
    /// Converts the cos to double radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToDoubleRadiansSin(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToDoubleRadiansSin();
    }
    
    /// <summary>
    /// Converts the cos to double radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToDoubleRadiansTan(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToDoubleRadiansTan();
    }
    
    /// <summary>
    /// Converts the cos to double radians cos sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D CosToDoubleRadiansCosSin(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToDoubleRadiansCosSin().ToLinVector2D();
    }

    
    /// <summary>
    /// Converts the cos to triple radians cos.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToTripleRadiansCos(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToTripleRadiansCos();
    }
    
    /// <summary>
    /// Converts the cos to triple radians sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToTripleRadiansSin(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToTripleRadiansSin();
    }
    
    /// <summary>
    /// Converts the cos to triple radians tan.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CosToTripleRadiansTan(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToTripleRadiansTan();
    }
    
    /// <summary>
    /// Converts the cos to triple radians cos sin.
    /// </summary>
    /// <param name="cosAngle">The cos angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D CosToTripleRadiansCosSin(this IFloat64Scalar cosAngle)
    {
        return cosAngle.ScalarValue.CosToTripleRadiansCosSin().ToLinVector2D();
    }


    /// <summary>
    /// Converts the sin to radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToRadiansCos(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToRadiansCos();
    }
    
    /// <summary>
    /// Converts the sin to radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToRadiansTan(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToRadiansTan();
    }

    
    /// <summary>
    /// Converts the sin to half radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToHalfRadiansCos(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToHalfRadiansCos();
    }
    
    /// <summary>
    /// Converts the sin to half radians sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToHalfRadiansSin(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToHalfRadiansSin();
    }
    
    /// <summary>
    /// Converts the sin to half radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToHalfRadiansTan(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToHalfRadiansTan();
    }

    /// <summary>
    /// Converts the sin to half radians cos sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D SinToHalfRadiansCosSin(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToHalfRadiansCosSin().ToLinVector2D();
    }

    
    /// <summary>
    /// Converts the sin to double radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToDoubleRadiansCos(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToDoubleRadiansCos();
    }
    
    /// <summary>
    /// Converts the sin to double radians sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToDoubleRadiansSin(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToDoubleRadiansSin();
    }
    
    /// <summary>
    /// Converts the sin to double radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToDoubleRadiansTan(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToDoubleRadiansTan();
    }
    
    /// <summary>
    /// Converts the sin to double radians cos sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D SinToDoubleRadiansCosSin(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToDoubleRadiansCosSin().ToLinVector2D();
    }


    /// <summary>
    /// Converts the sin to triple radians cos.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToTripleRadiansCos(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToTripleRadiansCos();
    }

    /// <summary>
    /// Converts the sin to triple radians sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToTripleRadiansSin(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToTripleRadiansSin();
    }
    
    /// <summary>
    /// Converts the sin to triple radians tan.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double SinToTripleRadiansTan(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToTripleRadiansTan();
    }
    
    /// <summary>
    /// Converts the sin to triple radians cos sin.
    /// </summary>
    /// <param name="sinAngle">The sin angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D SinToTripleRadiansCosSin(this IFloat64Scalar sinAngle)
    {
        return sinAngle.ScalarValue.SinToTripleRadiansCosSin().ToLinVector2D();
    }

    
    /// <summary>
    /// Converts the tan to radians cos.
    /// </summary>
    /// <param name="tanAngle">The tan angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToRadiansCos(this IFloat64Scalar tanAngle)
    {
        return tanAngle.ScalarValue.TanToRadiansCos();
    }
    
    /// <summary>
    /// Converts the tan to radians sin.
    /// </summary>
    /// <param name="tanAngle">The tan angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToRadiansSin(this IFloat64Scalar tanAngle)
    {
        return tanAngle.ScalarValue.TanToRadiansSin();
    }

    /// <summary>
    /// Converts the tan to radians cos sin.
    /// </summary>
    /// <param name="tanAngle">The tan angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D TanToRadiansCosSin(this IFloat64Scalar tanAngle)
    {
        return tanAngle.ScalarValue.TanToRadiansCosSin().ToLinVector2D();
    }

    
    /// <summary>
    /// Converts the tan squared to radians cos.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanSquaredToRadiansCos(this IFloat64Scalar angleTanSquared)
    {
        return angleTanSquared.ScalarValue.TanSquaredToRadiansCos();
    }

    /// <summary>
    /// Converts the tan squared to radians sin.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanSquaredToRadiansSin(this IFloat64Scalar angleTanSquared)
    {
        return angleTanSquared.ScalarValue.TanSquaredToRadiansSin();
    }

    /// <summary>
    /// Converts the tan squared to radians cos sin.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D TanSquaredToRadiansCosSin(this IFloat64Scalar angleTanSquared)
    {
        return angleTanSquared.ScalarValue.TanSquaredToRadiansCosSin().ToLinVector2D();
    }
    
    
    /// <summary>
    /// Converts the tan to double radians cos.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToDoubleRadiansCos(this IFloat64Scalar angleTan)
    {
        return angleTan.ScalarValue.TanToDoubleRadiansCos();
    }

    /// <summary>
    /// Converts the tan to double radians sin.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double TanToDoubleRadiansSin(this IFloat64Scalar angleTan)
    {
        return angleTan.ScalarValue.TanToDoubleRadiansSin();
    }

    /// <summary>
    /// Converts the tan to double radians cos sin.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D TanToDoubleRadiansCosSin(this IFloat64Scalar angleTan)
    {
        return angleTan.ScalarValue.TanToDoubleRadiansCosSin().ToLinVector2D();
    }


    /// <summary>
    /// Gets the radians.
    /// </summary>
    /// <param name="range">The range.</param>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    public static double GetRadians(this LinAngleRange range, double angleInRadians)
    {
        if (range is not (LinAngleRange.Positive360 or LinAngleRange.Negative360 or LinAngleRange.Symmetric180 or LinAngleRange.Symmetric360))
            return angleInRadians;

        // The remainder is exact, and has the sign of the angle. A full turn is added to it only
        // when needed, because this rounds away the low digits of small angles
        const double fullTurn = LinFloat64AngleExtensions.PiTimes2;
        const double halfTurn = LinFloat64AngleExtensions.Pi;

        var angle = angleInRadians % fullTurn;

        switch (range)
        {
            case LinAngleRange.Positive360:
                if (angle < 0) angle += fullTurn;

                // Tiny negative angles are rounded to a full turn, which is outside [0, full turn)
                return angle < fullTurn ? angle : 0d;

            case LinAngleRange.Negative360:
                if (angle > 0) angle -= fullTurn;

                return angle > -fullTurn ? angle : 0d;

            case LinAngleRange.Symmetric180:
                return angle > halfTurn
                    ? angle - fullTurn
                    : angle <= -halfTurn ? angle + fullTurn : angle;

            default: // Range strictly (-full turn, full turn)
                return angle;
        }
    }

    /// <summary>
    /// Gets the degrees.
    /// </summary>
    /// <param name="range">The range.</param>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    public static double GetDegrees(this LinAngleRange range, double angleInDegrees)
    {
        if (range is not (LinAngleRange.Positive360 or LinAngleRange.Negative360 or LinAngleRange.Symmetric180 or LinAngleRange.Symmetric360))
            return angleInDegrees;

        // The remainder is exact, and has the sign of the angle. A full turn is added to it only
        // when needed, because this rounds away the low digits of small angles
        const double fullTurn = 360d;
        const double halfTurn = 180d;

        var angle = angleInDegrees % fullTurn;

        switch (range)
        {
            case LinAngleRange.Positive360:
                if (angle < 0) angle += fullTurn;

                // Tiny negative angles are rounded to a full turn, which is outside [0, full turn)
                return angle < fullTurn ? angle : 0d;

            case LinAngleRange.Negative360:
                if (angle > 0) angle -= fullTurn;

                return angle > -fullTurn ? angle : 0d;

            case LinAngleRange.Symmetric180:
                return angle > halfTurn
                    ? angle - fullTurn
                    : angle <= -halfTurn ? angle + fullTurn : angle;

            default: // Range strictly (-full turn, full turn)
                return angle;
        }
    }
    
    /// <summary>
    /// Gets the directed angle from radians.
    /// </summary>
    /// <param name="range">The range.</param>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngleFromRadians(this LinAngleRange range, double angleInRadians)
    {
        var radians = range.GetRadians(angleInRadians);

        return LinFloat64DirectedAngle.FromRadians(radians);
    }
    
    /// <summary>
    /// Gets the directed angle from degrees.
    /// </summary>
    /// <param name="range">The range.</param>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngleFromDegrees(this LinAngleRange range, double angleInDegrees)
    {
        var radians = range.GetDegrees(angleInDegrees);

        return LinFloat64DirectedAngle.FromDegrees(radians);
    }

    /// <summary>
    /// Gets the polar angle from radians.
    /// </summary>
    /// <param name="range">The range.</param>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPolarAngleFromRadians(this LinAngleRange range, double angleInRadians)
    {
        var radians = range.GetRadians(angleInRadians);

        return LinFloat64PolarAngle.FromRadians(radians);
    }
    
    /// <summary>
    /// Gets the polar angle from degrees.
    /// </summary>
    /// <param name="range">The range.</param>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPolarAngleFromDegrees(this LinAngleRange range, double angleInDegrees)
    {
        var radians = range.GetDegrees(angleInDegrees);

        return LinFloat64PolarAngle.FromDegrees(radians);
    }


    /// <summary>
    /// Gets the polar angle.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPolarAngle(this Random randomGenerator)
    {
        var radians = randomGenerator.GetFloat64(-2, 2) * Math.PI;

        return LinFloat64PolarAngle.FromRadians(radians);
    }
    
    /// <summary>
    /// Gets the polar angle in quadrant.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <param name="quadrantIndex">The quadrant index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPolarAngleInQuadrant(this Random randomGenerator, int quadrantIndex)
    {
        var radians = (randomGenerator.GetFloat64(0, 1) + quadrantIndex % 4) * Math.PI / 2;

        return LinFloat64PolarAngle.FromRadians(radians);
    }
    
    /// <summary>
    /// Gets the polar angle from arc ratio.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <param name="maxAngleRatio">The max angle ratio.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPolarAngleFromArcRatio(this Random randomGenerator, double maxAngleRatio)
    {
        Debug.Assert(maxAngleRatio <= 1);

        return (randomGenerator.GetFloat64(0, maxAngleRatio) * Math.Tau).RadiansToPolarAngle();
    }

    /// <summary>
    /// Gets the polar angle from arc ratio.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <param name="minAngleRatio">The min angle ratio.</param>
    /// <param name="maxAngleRatio">The max angle ratio.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPolarAngleFromArcRatio(this Random randomGenerator, double minAngleRatio, double maxAngleRatio)
    {
        Debug.Assert(minAngleRatio >= -1 && maxAngleRatio <= 1);

        return (randomGenerator.GetFloat64(minAngleRatio, maxAngleRatio) * Math.Tau).RadiansToPolarAngle();
    }


    /// <summary>
    /// Gets the directed angle.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngle(this Random randomGenerator)
    {
        return (randomGenerator.GetFloat64(-2, 2) * Math.PI).RadiansToDirectedAngle();
    }

    /// <summary>
    /// Gets the directed angle in quadrant.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <param name="quadrantIndex">The quadrant index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngleInQuadrant(this Random randomGenerator, int quadrantIndex)
    {
        return ((randomGenerator.GetFloat64(0, 1) + quadrantIndex % 4) * Math.PI / 2).RadiansToDirectedAngle();
    }
    
    /// <summary>
    /// Gets the directed angle from ratio.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <param name="maxAngleRatio">The max angle ratio.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngleFromRatio(this Random randomGenerator, double maxAngleRatio)
    {
        Debug.Assert(maxAngleRatio <= 1);

        return (randomGenerator.GetFloat64(0, maxAngleRatio) * Math.Tau).RadiansToDirectedAngle();
    }

    /// <summary>
    /// Gets the directed angle from ratio.
    /// </summary>
    /// <param name="randomGenerator">The random generator.</param>
    /// <param name="minAngleRatio">The min angle ratio.</param>
    /// <param name="maxAngleRatio">The max angle ratio.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngleFromRatio(this Random randomGenerator, double minAngleRatio, double maxAngleRatio)
    {
        Debug.Assert(minAngleRatio >= -1 && maxAngleRatio <= 1);

        return (randomGenerator.GetFloat64(minAngleRatio, maxAngleRatio) * Math.Tau).RadiansToDirectedAngle();
    }
    
    

    
    /// <summary>
    /// Gets the phase as directed angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetPhaseAsDirectedAngle(this IPair<double> vector)
    {
        var r = vector.L2Norm();

        return r.IsZero() 
            ? LinFloat64DirectedAngle.Angle0 
            : LinFloat64DirectedAngle.FromCosSin(
                vector.Item1 / r, 
                vector.Item2 / r
            );
    }
    
    /// <summary>
    /// Gets the phase as directed angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetPhaseAsDirectedAngle(this IPair<double> vector, LinAngleRange range)
    {
        var r = vector.L2Norm();

        return r.IsZero() 
            ? LinFloat64DirectedAngle.Angle0 
            : LinFloat64DirectedAngle.FromCosSin(
                vector.Item1 / r, 
                vector.Item2 / r,
                range
            );
    }

    /// <summary>
    /// Gets the phase as polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPhaseAsPolarAngle(this IPair<double> vector)
    {
        var r = vector.L2Norm();

        return r.IsZero() 
            ? LinFloat64PolarAngle.Angle0 
            : LinFloat64PolarAngle.FromCosSin(
                vector.Item1 / r, 
                vector.Item2 / r
            );
    }


    /// <summary>
    /// Gets the phase as directed angle.
    /// </summary>
    /// <param name="complexNumber">The complex number.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetPhaseAsDirectedAngle(this Complex complexNumber)
    {
        var r = complexNumber.Magnitude;

        return r.IsZero() 
            ? LinFloat64DirectedAngle.Angle0 
            : LinFloat64DirectedAngle.FromCosSin(
                complexNumber.Real / r, 
                complexNumber.Imaginary / r
            );
    }
    
    /// <summary>
    /// Gets the phase as directed angle.
    /// </summary>
    /// <param name="complexNumber">The complex number.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetPhaseAsDirectedAngle(this Complex complexNumber, LinAngleRange range)
    {
        var r = complexNumber.Magnitude;

        return r.IsZero() 
            ? LinFloat64DirectedAngle.Angle0 
            : LinFloat64DirectedAngle.FromCosSin(
                complexNumber.Real / r, 
                complexNumber.Imaginary / r,
                range
            );
    }

    /// <summary>
    /// Gets the phase as polar angle.
    /// </summary>
    /// <param name="complexNumber">The complex number.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetPhaseAsPolarAngle(this Complex complexNumber)
    {
        var r = complexNumber.Magnitude;

        return r.IsZero() 
            ? LinFloat64PolarAngle.Angle0 
            : LinFloat64PolarAngle.FromCosSin(
                complexNumber.Real / r, 
                complexNumber.Imaginary / r
            );
    }


    /// <summary>
    /// The cosine and sine of the smallest angle between two vectors, in [0, pi].
    /// The angle satisfies tan(angle / 2) = |u1 - u2| / |u1 + u2| for the unit vectors u1, u2.
    /// This is accurate for all angles, unlike the inverse cosine of the dot product which loses
    /// half of the digits near 0 and pi (W. Kahan, "How Futile are Mindless Assessments of
    /// Roundoff in Floating-Point Computation?", 2006, section 12). The vectors can have any norms.
    /// By convention, the angle is a right angle if one of the vectors is zero.
    /// </summary>
    /// <param name="v1">The components of the first vector.</param>
    /// <param name="v2">The components of the second vector.</param>
    /// <returns>The cosine and sine of the angle.</returns>
    public static Pair<double> GetAngleCosSin(ReadOnlySpan<double> v1, ReadOnlySpan<double> v2)
    {
        var scale1 = 0d;
        var scale2 = 0d;

        foreach (var x in v1) scale1 = Math.Max(scale1, Math.Abs(x));
        foreach (var x in v2) scale2 = Math.Max(scale2, Math.Abs(x));

        if (scale1 == 0d || scale2 == 0d)
            return new Pair<double>(0d, 1d);

        var norm1 = 0d;
        var norm2 = 0d;

        foreach (var x in v1) norm1 += x / scale1 * (x / scale1);
        foreach (var x in v2) norm2 += x / scale2 * (x / scale2);

        norm1 = Math.Sqrt(norm1);
        norm2 = Math.Sqrt(norm2);

        var sumSquared = 0d;
        var differenceSquared = 0d;

        for (var i = 0; i < Math.Max(v1.Length, v2.Length); i++)
        {
            var x1 = i < v1.Length ? v1[i] / scale1 / norm1 : 0d;
            var x2 = i < v2.Length ? v2[i] / scale2 / norm2 : 0d;

            sumSquared += (x1 + x2) * (x1 + x2);
            differenceSquared += (x1 - x2) * (x1 - x2);
        }

        // The total is 4 for exactly normalized vectors
        var total = sumSquared + differenceSquared;

        return new Pair<double>(
            (sumSquared - differenceSquared) / total,
            2d * Math.Sqrt(sumSquared) * Math.Sqrt(differenceSquared) / total
        );
    }

    /// <summary>
    /// The cosine and sine of the smallest angle between two vectors, in [0, pi].
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The cosine and sine of the angle.</returns>
    public static Pair<double> GetAngleCosSin(this IPair<double> v1, IPair<double> v2)
    {
        return GetAngleCosSin([v1.Item1, v1.Item2], [v2.Item1, v2.Item2]);
    }

    /// <summary>
    /// The cosine and sine of the smallest angle between two vectors, in [0, pi].
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The cosine and sine of the angle.</returns>
    public static Pair<double> GetAngleCosSin(this ITriplet<double> v1, ITriplet<double> v2)
    {
        return GetAngleCosSin([v1.Item1, v1.Item2, v1.Item3], [v2.Item1, v2.Item2, v2.Item3]);
    }

    /// <summary>
    /// The cosine and sine of the smallest angle between two vectors, in [0, pi].
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The cosine and sine of the angle.</returns>
    public static Pair<double> GetAngleCosSin(this IQuad<double> v1, IQuad<double> v2)
    {
        return GetAngleCosSin([v1.Item1, v1.Item2, v1.Item3, v1.Item4], [v2.Item1, v2.Item2, v2.Item3, v2.Item4]);
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCosWithUnit(this IPair<double> v1, IPair<double> v2)
    {
        // The second vector is normalized again, which makes the result a true cosine
        return v1.GetAngleCos(v2);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCosWithE1(this ITriplet<double> v1)
    {
        var norm = v1.L2Norm();

        return norm == 0d ? 0d : (v1.Item1 / norm).Clamp(-1d, 1d);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCosWithE2(this ITriplet<double> v1)
    {
        var norm = v1.L2Norm();

        return norm == 0d ? 0d : (v1.Item2 / norm).Clamp(-1d, 1d);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCosWithE3(this ITriplet<double> v1)
    {
        var norm = v1.L2Norm();

        return norm == 0d ? 0d : (v1.Item3 / norm).Clamp(-1d, 1d);
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCosWithUnit(this ITriplet<double> v1, ITriplet<double> v2)
    {
        // The second vector is normalized again, which makes the result a true cosine
        return v1.GetAngleCos(v2);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCosWithUnit(this IQuad<double> v1, IQuad<double> v2)
    {
        // The second vector is normalized again, which makes the result a true cosine
        return v1.GetAngleCos(v2);
    }


    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetUnitVectorsAngleCos(this IPair<double> v1, IPair<double> v2)
    {
        Debug.Assert(
            v1.IsNearUnitVector() &&
            v2.IsNearUnitVector()
        );

        return Float64Utils.Clamp(
            v1.Item1 * v2.Item1 + 
            v1.Item2 * v2.Item2,
            -1,
            1
        );
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetUnitVectorsAngleCos(this ITriplet<double> v1, ITriplet<double> v2)
    {
        Debug.Assert(
            v1.IsNearUnitVector() &&
            v2.IsNearUnitVector()
        );

        return Float64Utils.Clamp(
            v1.Item1 * v2.Item1 + 
            v1.Item2 * v2.Item2 + 
            v1.Item3 * v2.Item3
            , -1, 1);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetUnitVectorsAngleCos(this IQuad<double> v1, IQuad<double> v2)
    {
        Debug.Assert(
            v1.IsNearUnitVector() &&
            v2.IsNearUnitVector()
        );

        return Float64Utils.Clamp(
            v1.Item1 * v2.Item1 +
                  v1.Item2 * v2.Item2 +
                  v1.Item3 * v2.Item3 +
                  v1.Item4 * v2.Item4, 
            -1, 
            1
        );
    }

    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCos(this IPair<double> v1, IPair<double> v2)
    {
        var s1 = Math.Max(Math.Abs(v1.Item1), Math.Abs(v1.Item2));
        var s2 = Math.Max(Math.Abs(v2.Item1), Math.Abs(v2.Item2));

        if (s1.IsZero() || s2.IsZero())
            return 0d;

        // Divide both vectors by their largest components so no intermediate
        // product can overflow; the angle is scale-invariant
        var x1 = v1.Item1 / s1;
        var y1 = v1.Item2 / s1;
        var x2 = v2.Item1 / s2;
        var y2 = v2.Item2 / s2;

        var dot = x1 * x2 + y1 * y2;
        var t2 = x1 * x1 + y1 * y1;
        var t3 = x2 * x2 + y2 * y2;

        return (dot / Math.Sqrt(t2 * t3)).Clamp(-1d, 1d);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCos(this ITriplet<double> v1, LinBasisVector v2)
    {
        var norm = v1.L2Norm();

        return norm == 0d ? 0d : (v1.GetComponent(v2) / norm).Clamp(-1d, 1d);
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCos(this ITriplet<double> v1, ITriplet<double> v2)
    {
        var s1 = Math.Max(Math.Abs(v1.Item1), Math.Max(Math.Abs(v1.Item2), Math.Abs(v1.Item3)));
        var s2 = Math.Max(Math.Abs(v2.Item1), Math.Max(Math.Abs(v2.Item2), Math.Abs(v2.Item3)));

        if (s1.IsZero() || s2.IsZero())
            return 0d;

        // Divide both vectors by their largest components so no intermediate
        // product can overflow; the angle is scale-invariant
        var x1 = v1.Item1 / s1;
        var y1 = v1.Item2 / s1;
        var z1 = v1.Item3 / s1;
        var x2 = v2.Item1 / s2;
        var y2 = v2.Item2 / s2;
        var z2 = v2.Item3 / s2;

        var t1 = x1 * x2 + y1 * y2 + z1 * z2;
        var t2 = x1 * x1 + y1 * y1 + z1 * z1;
        var t3 = x2 * x2 + y2 * y2 + z2 * z2;

        return (t1 / Math.Sqrt(t2 * t3)).Clamp(-1d, 1d);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetAngleCos(this IQuad<double> v1, IQuad<double> v2)
    {
        var s1 = Math.Max(Math.Max(Math.Abs(v1.Item1), Math.Abs(v1.Item2)), Math.Max(Math.Abs(v1.Item3), Math.Abs(v1.Item4)));
        var s2 = Math.Max(Math.Max(Math.Abs(v2.Item1), Math.Abs(v2.Item2)), Math.Max(Math.Abs(v2.Item3), Math.Abs(v2.Item4)));

        if (s1.IsZero() || s2.IsZero())
            return 0d;

        // Divide both vectors by their largest components so no intermediate
        // product can overflow; the angle is scale-invariant
        var x1 = v1.Item1 / s1;
        var y1 = v1.Item2 / s1;
        var z1 = v1.Item3 / s1;
        var w1 = v1.Item4 / s1;
        var x2 = v2.Item1 / s2;
        var y2 = v2.Item2 / s2;
        var z2 = v2.Item3 / s2;
        var w2 = v2.Item4 / s2;

        var t1 = x1 * x2 + y1 * y2 + z1 * z2 + w1 * w2;
        var t2 = x1 * x1 + y1 * y1 + z1 * z1 + w1 * w1;
        var t3 = x2 * x2 + y2 * y2 + z2 * z2 + w2 * w2;

        return (t1 / Math.Sqrt(t2 * t3)).Clamp(-1d, 1d);
    }


    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleWithUnit(this IPair<double> v1, IPair<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleWithE1(this ITriplet<double> v1)
    {
        var (cosAngle, sinAngle) = 
            GetAngleCosSin([v1.Item1, v1.Item2, v1.Item3], [1d, 0d, 0d]);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleWithE2(this ITriplet<double> v1)
    {
        var (cosAngle, sinAngle) = 
            GetAngleCosSin([v1.Item1, v1.Item2, v1.Item3], [0d, 1d, 0d]);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleWithE3(this ITriplet<double> v1)
    {
        var (cosAngle, sinAngle) = 
            GetAngleCosSin([v1.Item1, v1.Item2, v1.Item3], [0d, 0d, 1d]);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleWithUnit(this ITriplet<double> v1, ITriplet<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleWithUnit(this IQuad<double> v1, IQuad<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetUnitVectorsAngle(this IPair<double> v1, IPair<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetUnitVectorsAngle(this ITriplet<double> v1, ITriplet<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetUnitVectorsAngle(this IQuad<double> v1, IQuad<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngle(this IPair<double> v1, IPair<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }

    /// <summary>
    /// The signed angle in (-pi, pi] from the first vector to the second one. The vectors are scaled
    /// by their largest components, so the products do not overflow or underflow.
    /// </summary>
    private static double GetSignedRadians(double x1, double y1, double x2, double y2)
    {
        var s1 = Math.Max(Math.Abs(x1), Math.Abs(y1));
        var s2 = Math.Max(Math.Abs(x2), Math.Abs(y2));

        if (s1 == 0d || s2 == 0d) return 0d;

        x1 /= s1;
        y1 /= s1;
        x2 /= s2;
        y2 /= s2;

        return Math.Atan2(x1 * y2 - y1 * x2, x1 * x2 + y1 * y2);
    }

    /// <summary>
    /// Compute the CCW rotation required to rotate v1 so it aligns with v2
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleCCw(this IPair<double> v1, IPair<double> v2)
    {
        return LinFloat64PolarAngle.FromRadians(
            GetSignedRadians(v1.Item1, v1.Item2, v2.Item1, v2.Item2)
        );
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngle(this ITriplet<double> v1, ITriplet<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    
    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngle(this IQuad<double> v1, IQuad<double> v2)
    {
        var (cosAngle, sinAngle) = v1.GetAngleCosSin(v2);

        return LinFloat64PolarAngle.FromCosSin(cosAngle, sinAngle);
    }
    

    /// <summary>
    /// Find the angle between points (p1, p0, p2); i.e. p0 is the head of the angle
    /// </summary>
    /// <param name="p0">The p 0.</param>
    /// <param name="p1">The first point.</param>
    /// <param name="p2">The second point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleFromPoints(this IPair<double> p0, IPair<double> p1, IPair<double> p2)
    {
        var v1 = LinFloat64Vector2D.Create(
            p1.Item1 - p0.Item1,
            p1.Item2 - p0.Item2
        );

        var v2 = LinFloat64Vector2D.Create(
            p2.Item1 - p0.Item1,
            p2.Item2 - p0.Item2
        );

        return v1.GetAngle(v2);
    }

    /// <summary>
    /// Find the angle between points (p1, p0, p2); i.e. p0 is the head of the angle
    /// </summary>
    /// <param name="p0">The p 0.</param>
    /// <param name="p1">The first point.</param>
    /// <param name="p2">The second point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleFromPoints(this ITriplet<double> p0, ITriplet<double> p1, ITriplet<double> p2)
    {
        var v1 = LinFloat64Vector3D.Create(
            p1.Item1 - p0.Item1,
            p1.Item2 - p0.Item2,
            p1.Item3 - p0.Item3
        );

        var v2 = LinFloat64Vector3D.Create(
            p2.Item1 - p0.Item1,
            p2.Item2 - p0.Item2,
            p2.Item3 - p0.Item3
        );

        return v1.GetAngle(v2);
    }
    
    /// <summary>
    /// Find the angle between points (p1, p0, p2); i.e. p0 is the head of the angle
    /// </summary>
    /// <param name="p0">The p 0.</param>
    /// <param name="p1">The first point.</param>
    /// <param name="p2">The second point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle GetAngleFromPoints(this IQuad<double> p0, IQuad<double> p1, IQuad<double> p2)
    {
        var v1 = LinFloat64Vector4D.Create(
            p1.Item1 - p0.Item1,
            p1.Item2 - p0.Item2,
            p1.Item3 - p0.Item3,
            p1.Item4 - p0.Item4
        );

        var v2 = LinFloat64Vector4D.Create(
            p2.Item1 - p0.Item1,
            p2.Item2 - p0.Item2,
            p2.Item3 - p0.Item3,
            p2.Item4 - p0.Item4
        );

        return v1.GetAngle(v2);
    }

    
    /// <summary>
    /// Find the directed angle between this vector and another
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngle(this IPair<double> v1, IPair<double> v2)
    {
        return LinFloat64DirectedAngle.FromRadians(
            GetSignedRadians(v1.Item1, v1.Item2, v2.Item1, v2.Item2)
        );
    }

    /// <summary>
    /// Find the directed angle from three points ABC
    /// </summary>
    /// <param name="pointA">The point a.</param>
    /// <param name="pointB">The point b.</param>
    /// <param name="pointC">The point c.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle GetDirectedAngleFromPoints(this IPair<double> pointA, IPair<double> pointB, IPair<double> pointC)
    {
        var v1X = pointA.Item1 - pointB.Item1;
        var v1Y = pointA.Item2 - pointB.Item2;
        var v2X = pointC.Item1 - pointB.Item1;
        var v2Y = pointC.Item2 - pointB.Item2;
        
        return LinFloat64DirectedAngle.FromRadians(
            GetSignedRadians(v1X, v1Y, v2X, v2Y)
        );
    }


    /// <summary>
    /// Converts the cos to polar angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle CosToPolarAngle(this double angleCos)
    {
        return LinFloat64PolarAngle.FromCos(angleCos);
    }
    
    /// <summary>
    /// Converts the cos to polar angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle CosToPolarAngle(this IFloat64Scalar angleCos)
    {
        return LinFloat64PolarAngle.FromCos(angleCos.ScalarValue);
    }

    /// <summary>
    /// Converts the sin to polar angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle SinToPolarAngle(this double angleSin)
    {
        return LinFloat64PolarAngle.FromSin(angleSin);
    }
    
    /// <summary>
    /// Converts the sin to polar angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle SinToPolarAngle(this IFloat64Scalar angleSin)
    {
        return LinFloat64PolarAngle.FromSin(angleSin.ScalarValue);
    }

    /// <summary>
    /// Converts the tan to polar angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TanToPolarAngle(this double angleTan)
    {
        return LinFloat64PolarAngle.FromTan(angleTan);
    }
    
    /// <summary>
    /// Converts the tan to polar angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TanToPolarAngle(this IFloat64Scalar angleTan)
    {
        return LinFloat64PolarAngle.FromTan(angleTan.ScalarValue);
    }
    
    /// <summary>
    /// Converts the cos to double polar angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle CosToDoublePolarAngle(this double angleCos)
    {
        return LinFloat64PolarAngle.DoubleAngleFromCos(angleCos);
    }

    /// <summary>
    /// Converts the cos to double polar angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle CosToDoublePolarAngle(this IFloat64Scalar angleCos)
    {
        return LinFloat64PolarAngle.DoubleAngleFromCos(angleCos.ScalarValue);
    }
    
    /// <summary>
    /// Converts the sin to double polar angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle SinToDoublePolarAngle(this double angleSin)
    {
        return LinFloat64PolarAngle.DoubleAngleFromSin(angleSin);
    }

    /// <summary>
    /// Converts the sin to double polar angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle SinToDoublePolarAngle(this IFloat64Scalar angleSin)
    {
        return LinFloat64PolarAngle.DoubleAngleFromSin(angleSin.ScalarValue);
    }
    
    /// <summary>
    /// Converts the tan to double polar angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TanToDoublePolarAngle(this double angleTan)
    {
        return LinFloat64PolarAngle.DoubleAngleFromTan(angleTan);
    }

    /// <summary>
    /// Converts the tan to double polar angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TanToDoublePolarAngle(this IFloat64Scalar angleTan)
    {
        return LinFloat64PolarAngle.DoubleAngleFromTan(angleTan.ScalarValue);
    }
    
    /// <summary>
    /// Converts the cos to half polar angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle CosToHalfPolarAngle(this double angleCos)
    {
        return LinFloat64PolarAngle.HalfAngleFromCos(angleCos);
    }
    
    /// <summary>
    /// Converts the cos to half polar angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle CosToHalfPolarAngle(this IFloat64Scalar angleCos)
    {
        return LinFloat64PolarAngle.HalfAngleFromCos(angleCos.ScalarValue);
    }

    /// <summary>
    /// Converts the degrees to polar angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DegreesToPolarAngle(this int angleInDegrees)
    {
        return LinFloat64PolarAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to polar angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DegreesToPolarAngle(this float angleInDegrees)
    {
        return LinFloat64PolarAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to polar angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DegreesToPolarAngle(this double angleInDegrees)
    {
        return LinFloat64PolarAngle.FromDegrees(angleInDegrees);
    }
    
    /// <summary>
    /// Converts the degrees to polar angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DegreesToPolarAngle(this IFloat64Scalar angleInDegrees)
    {
        return LinFloat64PolarAngle.FromDegrees(angleInDegrees.ScalarValue);
    }

    
    /// <summary>
    /// Converts the cos to directed angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle CosToDirectedAngle(this double angleCos)
    {
        return LinFloat64DirectedAngle.FromCos(angleCos);
    }
    
    /// <summary>
    /// Converts the cos to directed angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle CosToDirectedAngle(this IFloat64Scalar angleCos)
    {
        return LinFloat64DirectedAngle.FromCos(angleCos);
    }

    /// <summary>
    /// Converts the sin to directed angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle SinToDirectedAngle(this double angleSin)
    {
        return LinFloat64DirectedAngle.FromSin(angleSin);
    }
    
    /// <summary>
    /// Converts the sin to directed angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle SinToDirectedAngle(this IFloat64Scalar angleSin)
    {
        return LinFloat64DirectedAngle.FromSin(angleSin);
    }

    /// <summary>
    /// Converts the tan to directed angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TanToDirectedAngle(this double angleTan)
    {
        return LinFloat64DirectedAngle.FromTan(angleTan);
    }
    
    /// <summary>
    /// Converts the tan to directed angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TanToDirectedAngle(this IFloat64Scalar angleTan)
    {
        return LinFloat64DirectedAngle.FromTan(angleTan);
    }
    
    /// <summary>
    /// Converts the cos to double directed angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle CosToDoubleDirectedAngle(this double angleCos)
    {
        return LinFloat64DirectedAngle.DoubleAngleFromCos(angleCos);
    }

    /// <summary>
    /// Converts the cos to double directed angle.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle CosToDoubleDirectedAngle(this IFloat64Scalar angleCos)
    {
        return LinFloat64DirectedAngle.DoubleAngleFromCos(angleCos.ScalarValue);
    }
    
    /// <summary>
    /// Converts the sin to double directed angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle SinToDoubleDirectedAngle(this double angleSin)
    {
        return LinFloat64DirectedAngle.DoubleAngleFromSin(angleSin);
    }

    /// <summary>
    /// Converts the sin to double directed angle.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle SinToDoubleDirectedAngle(this IFloat64Scalar angleSin)
    {
        return LinFloat64DirectedAngle.DoubleAngleFromSin(angleSin.ScalarValue);
    }
    
    /// <summary>
    /// Converts the tan to double directed angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TanToDoubleDirectedAngle(this double angleTan)
    {
        return LinFloat64DirectedAngle.DoubleAngleFromTan(angleTan);
    }

    /// <summary>
    /// Converts the tan to double directed angle.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TanToDoubleDirectedAngle(this IFloat64Scalar angleTan)
    {
        return LinFloat64DirectedAngle.DoubleAngleFromTan(angleTan.ScalarValue);
    }


    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this int angleInDegrees)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this int angleInDegrees, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees, range);
    }
    
    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this float angleInDegrees)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this float angleInDegrees, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees, range);
    }

    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this double angleInDegrees)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this double angleInDegrees, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees, range);
    }
    
    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this Float64Scalar angleInDegrees)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees.ScalarValue);
    }
    
    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this Float64Scalar angleInDegrees, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees.ScalarValue, range);
    }

    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this IFloat64Scalar angleInDegrees)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees.ScalarValue);
    }

    /// <summary>
    /// Converts the degrees to directed angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DegreesToDirectedAngle(this IFloat64Scalar angleInDegrees, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromDegrees(angleInDegrees.ScalarValue, range);
    }

    
    /// <summary>
    /// Converts the degrees to turn angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DegreesToTurnAngle(this int angleInDegrees)
    {
        return LinFloat64TurnAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to turn angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DegreesToTurnAngle(this float angleInDegrees)
    {
        return LinFloat64TurnAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to turn angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DegreesToTurnAngle(this double angleInDegrees)
    {
        return LinFloat64TurnAngle.FromDegrees(angleInDegrees);
    }

    /// <summary>
    /// Converts the degrees to turn angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DegreesToTurnAngle(this Float64Scalar angleInDegrees)
    {
        return LinFloat64TurnAngle.FromDegrees(angleInDegrees.ScalarValue);
    }
    
    /// <summary>
    /// Converts the degrees to turn angle.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DegreesToTurnAngle(this IFloat64Scalar angleInDegrees)
    {
        return LinFloat64TurnAngle.FromDegrees(angleInDegrees.ScalarValue);
    }


    /// <summary>
    /// Converts the radians to polar angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle RadiansToPolarAngle(this float angleInRadians)
    {
        return LinFloat64PolarAngle.FromRadians(angleInRadians);
    }
    
    /// <summary>
    /// Converts the radians to polar angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle RadiansToPolarAngle(this double angleInRadians)
    {
        return LinFloat64PolarAngle.FromRadians(angleInRadians);
    }
    
    /// <summary>
    /// Converts the radians to polar angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle RadiansToPolarAngle(this Float64Scalar angleInRadians)
    {
        return LinFloat64PolarAngle.FromRadians(angleInRadians.ScalarValue);
    }

    /// <summary>
    /// Converts the radians to polar angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle RadiansToPolarAngle(this IFloat64Scalar angleInRadians)
    {
        return LinFloat64PolarAngle.FromRadians(angleInRadians.ScalarValue);
    }


    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this float angleInRadians)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians);
    }

    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this float angleInRadians, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians, range);
    }

    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this double angleInRadians)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians);
    }

    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this double angleInRadians, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians, range);
    }
    
    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this Float64Scalar angleInRadians)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians.ScalarValue);
    }

    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this Float64Scalar angleInRadians, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians.ScalarValue, range);
    }

    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this IFloat64Scalar angleInRadians)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians.ScalarValue);
    }

    /// <summary>
    /// Converts the radians to directed angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle RadiansToDirectedAngle(this IFloat64Scalar angleInRadians, LinAngleRange range)
    {
        return LinFloat64DirectedAngle.FromRadians(angleInRadians.ScalarValue, range);
    }

    
    /// <summary>
    /// Converts the radians to turn angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle RadiansToTurnAngle(this float angleInRadians)
    {
        return LinFloat64TurnAngle.FromRadians(angleInRadians);
    }

    /// <summary>
    /// Converts the radians to turn angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle RadiansToTurnAngle(this double angleInRadians)
    {
        return LinFloat64TurnAngle.FromRadians(angleInRadians);
    }

    /// <summary>
    /// Converts the radians to turn angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle RadiansToTurnAngle(this Float64Scalar angleInRadians)
    {
        return LinFloat64TurnAngle.FromRadians(angleInRadians.ScalarValue);
    }

    /// <summary>
    /// Converts the radians to turn angle.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle RadiansToTurnAngle(this IFloat64Scalar angleInRadians)
    {
        return LinFloat64TurnAngle.FromRadians(angleInRadians.ScalarValue);
    }


    /// <summary>
    /// Linearly interpolates the value.
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle Lerp(this double t, ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        Debug.Assert(t.IsValid() && t is >= 0 and <= 1);

        return ((1.0d - t) * angle1.DegreesValue + t * angle2.DegreesValue).DegreesToDirectedAngle();
    }

    /// <summary>
    /// Linearly interpolates the value.
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle Lerp(this double t, ILinFloat64Angle angle2)
    {
        Debug.Assert(t.IsValid() && t is >= 0 and <= 1);

        return (t * angle2.DegreesValue).DegreesToDirectedAngle();
    }

    
}
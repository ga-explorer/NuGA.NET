using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D
{
    /// <summary>
    /// Implements the complete dual‑quaternion algebra for points, lines, and planes
    /// as described in:
    ///   - "Dual quaternion representation of points, lines and planes" (2025)
    ///   - "Dual quaternion representation of geometrical motion in 3D space" (2026)
    /// All methods are static, allocation‑free, and numerically guarded.
    /// </summary>
    public static class LinFloat64DualQuaternionGeometryUtils
    {
        // ------------------------------------------------------------------------
        //  Geometric constructions – lines, planes, points (Table 4 rows A‑Q)
        // ------------------------------------------------------------------------

        /// <summary>
        /// C: Line defined by a free vector V and an affine point P.<br/>
        /// Formula: V⁺ + P × V⁺
        /// </summary>
        public static LinFloat64DualQuaternion LineByPointAndDirection(in LinFloat64DualQuaternion v, in LinFloat64DualQuaternion p)
        {
            var direction = v.DualPart.VectorPart();

            return LinFloat64DualQuaternion.Line(
                direction * p.RealPart.Scalar,
                p.DualPart.VectorPart().VectorCross(direction)
            );
        }

        /// <summary>
        /// D: Line through the origin (O = 1) and an affine point P.
        /// Simplified to L = p + 0·ε.
        /// </summary>
        public static LinFloat64DualQuaternion LineThroughOriginAndPoint(in LinFloat64DualQuaternion p)
        {
            return LinFloat64DualQuaternion.Line(
                p.DualPart.VectorPart(), 
                LinFloat64Bivector3D.Zero
            );
        }

        /// <summary>
        /// G: Plane containing a line L and a free vector U.<br/>
        /// Formula: (V⁺ × U)⁺ - (L⁺, U)
        /// </summary>
        public static LinFloat64DualQuaternion PlaneContainingLineAndDirection(in LinFloat64DualQuaternion l, in LinFloat64DualQuaternion u)
        {
            var direction = u.DualPart.VectorPart();

            return LinFloat64DualQuaternion.Plane(
                l.RealPart.VectorPart().VectorCross(direction),
                -direction.VectorDot(l.DualPart.VectorPart())
            );
        }

        /// <summary>
        /// H: Plane containing a line and the origin.<br/>
        /// Formula: M⁺  (the dualized moment of L)
        /// </summary>
        public static LinFloat64DualQuaternion PlaneContainingLineAndOrigin(in LinFloat64DualQuaternion l)
        {
            return LinFloat64DualQuaternion.Create(l.DualPart, LinFloat64Quaternion.Zero);
        }

        /// <summary>
        /// K: Line through point mass Pw perpendicular to a plane Π.<br/>
        /// Formula: P × Π - (P, Π⁺)
        /// </summary>
        public static LinFloat64DualQuaternion PerpendicularLineThroughPointAndPlane(in LinFloat64DualQuaternion pw, in LinFloat64DualQuaternion pi)
        {
            var normal = pi.RealPart.VectorPart();

            return LinFloat64DualQuaternion.Line(
                normal * pw.RealPart.Scalar,
                pw.DualPart.VectorPart().VectorCross(normal)
            );
        }

        /// <summary>
        /// L: Plane containing a line L and perpendicular to a plane Π.<br/>
        /// Formula: (V × Π)⁺ - (Π⁺, L⁺)   (V = direction of L)
        /// </summary>
        public static LinFloat64DualQuaternion PlaneContainingLineAndPerpendicularToPlane(in LinFloat64DualQuaternion l, in LinFloat64DualQuaternion pi)
        {
            var normal = pi.RealPart.VectorPart();

            return LinFloat64DualQuaternion.Plane(
                l.RealPart.VectorPart().VectorCross(normal),
                -normal.VectorDot(l.DualPart.VectorPart())
            );
        }

        /// <summary>
        /// M: Plane containing point mass Pw and perpendicular to a line L.<br/>
        /// Formula: (V × P)⁺ - (L, P)   (V = direction of L)
        /// </summary>
        public static LinFloat64DualQuaternion PlaneContainingPointAndPerpendicularToLine(in LinFloat64DualQuaternion pw, in LinFloat64DualQuaternion l)
        {
            var direction = l.RealPart.VectorPart();

            return LinFloat64DualQuaternion.Plane(
                direction * pw.RealPart.Scalar,
                -direction.VectorDot(pw.DualPart.VectorPart())
            );
        }

        /// <summary>
        /// N: Point mass on line L closest to the origin.<br/>
        /// Formula: (L, L) + L × L⁺
        /// </summary>
        public static LinFloat64DualQuaternion ClosestPointOnLineToOrigin(in LinFloat64DualQuaternion l)
        {
            var scalar = l.ScalarProduct(l);                     // (L,L) = ||v||²
            var cross = l.ScrewProduct(l.Dual());             // L × L⁺
            // (L,L) is a real number (dual part zero).  Add as weight.
            var weight = LinFloat64Quaternion.FromScalar(scalar.Real);
            return LinFloat64DualQuaternion.Create(weight, cross.RealPart);
        }

        /// <summary>
        /// O: Point mass on plane Π closest to the origin.<br/>
        /// Formula: (Π, Π⁺) - Π × Π⁺
        /// </summary>
        public static LinFloat64DualQuaternion ClosestPointOnPlaneToOrigin(in LinFloat64DualQuaternion pi)
        {
            var normal = pi.RealPart.VectorPart();

            return LinFloat64DualQuaternion.Point(
                normal * -pi.DualPart.Scalar,
                normal.L2NormSquared()
            );
        }

        /// <summary>
        /// P: Farthest plane from origin containing line L.<br/>
        /// Formula: (L⁺, L⁺) + L⁺ × L
        /// </summary>
        public static LinFloat64DualQuaternion FarthestPlaneFromOriginContainingLine(in LinFloat64DualQuaternion l)
        {
            var direction = l.RealPart.VectorPart();
            var moment = l.DualPart.VectorPart();

            return LinFloat64DualQuaternion.Plane(
                direction.VectorCross(moment),
                -moment.L2NormSquared()
            );
        }

        /// <summary>
        /// Q: Farthest plane from origin containing a point mass Pw.<br/>
        /// Formula: (P, P⁺) - P × P⁺
        /// </summary>
        public static LinFloat64DualQuaternion FarthestPlaneFromOriginContainingPoint(in LinFloat64DualQuaternion pw)
        {
            var position = pw.DualPart.VectorPart();

            return LinFloat64DualQuaternion.Plane(
                position * pw.RealPart.Scalar,
                -position.L2NormSquared()
            );
        }
        
        
        // =====================================================================
        // INTERSECTIONS AND SPANS (TABLE 4)
        // =====================================================================

        /// <summary>
        /// Gets the line passing through two point masses.
        /// Handles projective weights inherently avoiding division and GC churn.
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64DualQuaternion LineFromPoints(in LinFloat64DualQuaternion p1, in LinFloat64DualQuaternion p2)
        {
            var w1 = p1.RealPart.Scalar;
            var w2 = p2.RealPart.Scalar;
            var p = p1.DualPart.VectorPart();
            var q = p2.DualPart.VectorPart();

            // Mathematically scales the direction by w1*w2 to remain homogeneous
            var v = q * w1 - p * w2;
            var m = LinFloat64Vector3D.Create(
                p.Y * q.Z - p.Z * q.Y,
                p.Z * q.X - p.X * q.Z,
                p.X * q.Y - p.Y * q.X
            );

            return LinFloat64DualQuaternion.Line(v, m);
        }

        /// <summary>
        /// Gets the plane containing a line and a point mass[cite: 502].
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64DualQuaternion PlaneFromLineAndPoint(in LinFloat64DualQuaternion line, in LinFloat64DualQuaternion point)
        {
            var v = line.RealPart.VectorPart();
            var m = line.DualPart.VectorPart();
            var p = point.DualPart.VectorPart();
            var w = point.RealPart.Scalar; // Supports affine (w=1) and mass points

            var vCrossP = LinFloat64Vector3D.Create(
                v.Y * p.Z - v.Z * p.Y,
                v.Z * p.X - v.X * p.Z,
                v.X * p.Y - v.Y * p.X
            );

            var n = vCrossP + m * w;
            var d = -(m.X * p.X + m.Y * p.Y + m.Z * p.Z);

            return LinFloat64DualQuaternion.Plane(n, d);
        }
        
        /// <summary>
        /// Gets the line of intersection of two planes[cite: 1005].
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64DualQuaternion IntersectPlanes(in LinFloat64DualQuaternion plane1, in LinFloat64DualQuaternion plane2)
        {
            var n1 = plane1.RealPart.VectorPart();
            var d1 = plane1.DualPart.Scalar;
            var n2 = plane2.RealPart.VectorPart();
            var d2 = plane2.DualPart.Scalar;

            var v = LinFloat64Vector3D.Create(
                n1.Y * n2.Z - n1.Z * n2.Y,
                n1.Z * n2.X - n1.X * n2.Z,
                n1.X * n2.Y - n1.Y * n2.X
            );
            
            // The moment p x (n1 x n2) for a point p with n1.p + d1 = n2.p + d2 = 0
            var m = n2 * d1 - n1 * d2;

            return LinFloat64DualQuaternion.Line(v, m);
        }

        /// <summary>
        /// Gets the point mass intersection of a line and a plane[cite: 502].
        /// Generates a homogeneous projective point mass to prevent division by zero.
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64DualQuaternion IntersectLinePlane(in LinFloat64DualQuaternion line, in LinFloat64DualQuaternion plane)
        {
            var v = line.RealPart.VectorPart();
            var m = line.DualPart.VectorPart();
            var n = plane.RealPart.VectorPart();
            var d = plane.DualPart.Scalar;

            var vDotN = v.X * n.X + v.Y * n.Y + v.Z * n.Z;
            
            if (Math.Abs(vDotN) <= Float64Utils.DefaultTolerance * v.L2Norm() * n.L2Norm())
                throw new InvalidOperationException("The line and plane are parallel and do not intersect.");

            // Returns a projective mass point. Affine coordinates are p / w. For a point p on both
            // elements: n x m = n x (p x v) = (n.v) p - (n.p) v = (n.v) p + d v
            var p = n.VectorCross(m) - v * d;
            return LinFloat64DualQuaternion.Point(p, weight: vDotN); 
        }

    }
}
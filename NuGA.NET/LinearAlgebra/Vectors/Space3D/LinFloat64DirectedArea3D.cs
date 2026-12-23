using NuGA.NET.LinearAlgebra.Angles;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Gets the i algebraic element.
/// </summary>
public readonly record struct LinFloat64DirectedArea3D(LinFloat64Vector3D Direction1, LinFloat64Vector3D Direction2) :
    IAlgebraicElement
{
    /// <summary>
    /// Gets the angle.
    /// </summary>
    public ILinFloat64Angle Angle
        => Direction1.GetAngle(Direction2);

    /// <summary>
    /// Gets the bivector.
    /// </summary>
    public LinFloat64Bivector3D Bivector
        => Direction1.VectorOp(Direction2);

    /// <summary>
    /// Gets the normal.
    /// </summary>
    public LinFloat64Vector3D Normal
        => Direction1.VectorCross(Direction2);

    /// <summary>
    /// Gets the unit normal.
    /// </summary>
    public LinFloat64Vector3D UnitNormal
        => Direction1.VectorUnitCross(Direction2);


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64DirectedArea3D"/> type.
    /// </summary>
    /// <param name="direction1">The first direction.</param>
    public LinFloat64DirectedArea3D(ILinFloat64Vector3D direction1)
        : this(direction1.ToLinVector3D(), direction1.GetNormal())
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64DirectedArea3D"/> type.
    /// </summary>
    /// <param name="direction1">The first direction.</param>
    /// <param name="direction2">The second direction.</param>
    public LinFloat64DirectedArea3D(ILinFloat64Vector3D direction1, ILinFloat64Vector3D direction2)
        : this(direction1.ToLinVector3D(), direction2.ToLinVector3D())
    {
    }


    /// <summary>
    /// Splits this object into its components.
    /// </summary>
    /// <param name="direction1">The first direction.</param>
    /// <param name="direction2">The second direction.</param>
    public void Deconstruct(out LinFloat64Vector3D direction1, out LinFloat64Vector3D direction2)
    {
        direction1 = Direction1;
        direction2 = Direction2;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return Direction1.IsValid() &&
               Direction2.IsValid();
    }
}
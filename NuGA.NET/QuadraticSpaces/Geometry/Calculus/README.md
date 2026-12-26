# Rates of objects and motions in CGA and PGA

The methods of `CanonicalCGaGeometricSpace`, `WittCGaGeometricSpace` and `PGaGeometricSpace` also accept arguments that carry
rates. Then the result has rates too. A call with plain arguments gives the same result as before.

```csharp
var pga = PGaGeometricSpace.Create(3);
var calculus = pga.EuclideanSpaceBase.GetCalculus();

// A body turns by 0.8 rad about a moving axis. The rate of the angle is 2 rad/s.
var axisPoint = calculus.Variable(DenseVector.OfArray([1, 0, 0])).WithRates(DenseVector.OfArray([0, 0.5, 0]));
var angle = Float64ScalarJet.FromRates(0.8, [2]);
var motor = pga.ScrewMotion3D(axisPoint, DenseVector.OfArray([0, 0, 1]), angle, 0.3);
var corner = pga.DecodePoint(motor.MapSubspace(pga.Point(DenseVector.OfArray([2, 1, 0]))));
var velocity = corner.Derivative();

// The motion of the whole body: angular velocity, screw axis and pitch.
var twist = pga.GetVelocity(motor);
var same = twist.At(corner.Value);

// The circle through three points, one of which moves.
var cga = CanonicalCGaGeometricSpace.Create(3);
var center = calculus.Differential(
    p => cga.DecodeOpnsRound(cga.OpnsRealRound(cga.EuclideanSpaceBase,
        p, DenseVector.OfArray([0, 1, 0]), DenseVector.OfArray([-1, 0, 0]))).Center,
    DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([1, 0, 0]));
```

| Argument | Type with rates |
| --- | --- |
| Euclidean vector or point | `VectorTangent` of the Euclidean space, or a plain vector |
| Number or angle in radians | `Float64ScalarJet`, or a plain number |
| Attitude | `SubspaceTangent` of the Euclidean space, or a plain subspace |

* **Encoders:** points, spheres, hyperplanes, and all OPNS and IPNS rounds, flats, tangents and directions.
* **Decoders** return `CGaBladeComponentsTangent`: attitude, normal, centre, squared radius, radius and weight. For PGA they
  return `PGaPlaneTangent`, `PGaLineTangent` and `PGaFlatTangent`.
* **Versors:** translations, rotations, scalings, transversions, inversions, reflections, screw and loxodromic motions, and
  `MotorInterpolate` and `MotorLookAt3D`.
* **Motions:** `DecodeMotion` gives the rotation, translation and scale of a versor. `GetVelocity` gives the velocity of the body
  as a `RigidVelocity`, in the fixed frame or in the frame of the body.
* **PGA decoders** without rates are in `PGaGeometricSpace.Decoders.cs`: `DecodePoint`, `DecodeDirection`, `DecodeLine3D`,
  `DecodeHyperPlane`, `DecodeFlat` and `IsIdeal`.
* Where a rate does not exist, an exception says why. Examples are the radius of a round with radius zero, and the distance of a
  point that lies on the flat.

The change of an object is a velocity field of the space: translation, rotation, scaling and transversion. The Math Guide of
NuGApy derives the rules, in the section "Rates of geometric objects and moving bodies".
`Validations/Calculus/GeometryCalculusAccuracyEvaluator.cs` compares them with 128-bit references.

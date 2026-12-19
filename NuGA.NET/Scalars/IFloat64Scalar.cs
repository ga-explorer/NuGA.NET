namespace NuGA.NET.Scalars;

public interface IFloat64Scalar :
    IFloat64ScalarAlgebraElement
{
    double ScalarValue { get; }

    Float64Scalar ToScalar();
}
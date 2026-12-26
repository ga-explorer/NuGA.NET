using System.Numerics;
using NuGA.NET.Scalars;
using Xunit;

namespace NuGA.NET.Tests.Calculus;

/// <summary>Checks the derivatives of functions of one number.</summary>
public class ScalarJetTests
{
    public static TheoryData<string, double> Cases => new()
    {
        { "exp", 0.7 }, { "log", 1.9 }, { "sqrt", 2.3 }, { "sin", 0.4 }, { "cos", 0.4 }, { "tan", 0.4 }, { "sinh", 0.8 },
        { "cosh", 0.8 }, { "tanh", 0.8 }, { "asin", 0.3 }, { "acos", 0.3 }, { "atan", 1.7 }, { "asinh", 1.2 },
        { "acosh", 1.6 }, { "atanh", 0.45 }, { "pow", 1.3 }, { "mix", 0.6 }
    };

    private static Float64ScalarJet Apply(string name, Float64ScalarJet x) => name switch
    {
        "exp" => x.Exp(), "log" => x.Log(), "sqrt" => x.Sqrt(), "sin" => x.Sin(), "cos" => x.Cos(), "tan" => x.Tan(),
        "sinh" => x.Sinh(), "cosh" => x.Cosh(), "tanh" => x.Tanh(), "asin" => x.Asin(), "acos" => x.Acos(),
        "atan" => x.Atan(), "asinh" => x.Asinh(), "acosh" => x.Acosh(), "atanh" => x.Atanh(), "pow" => x.Pow(-2.5),
        _ => (x * x - 3) / (x.Cos() + 2) * x.Pow(x) - 1 / x
    };

    private static Complex Apply(string name, Complex x) => name switch
    {
        "exp" => Complex.Exp(x), "log" => Complex.Log(x), "sqrt" => Complex.Sqrt(x), "sin" => Complex.Sin(x),
        "cos" => Complex.Cos(x), "tan" => Complex.Tan(x), "sinh" => Complex.Sinh(x), "cosh" => Complex.Cosh(x),
        "tanh" => Complex.Tanh(x), "asin" => Complex.Asin(x), "acos" => Complex.Acos(x), "atan" => Complex.Atan(x),
        "asinh" => Complex.Log(x + Complex.Sqrt(x * x + 1)), "acosh" => Complex.Log(x + Complex.Sqrt(x * x - 1)),
        "atanh" => 0.5 * Complex.Log((1 + x) / (1 - x)), "pow" => Complex.Pow(x, -2.5),
        _ => (x * x - 3) / (Complex.Cos(x) + 2) * Complex.Exp(x * Complex.Log(x)) - 1 / x
    };

    /// <summary>Compares with Taylor coefficients from the Cauchy integral on a circle.</summary>
    [Theory, MemberData(nameof(Cases))]
    public void HigherDerivatives(string name, double x)
    {
        const int order = 4, count = 64;
        const double radius = 0.12;
        var jet = Apply(name, Float64ScalarJet.Variable(x, 1, order));
        for (var k = 0; k <= order; k++)
        {
            var sum = Complex.Zero;
            for (var i = 0; i < count; i++)
            {
                var angle = 2 * Math.PI * i / count;
                sum += Apply(name, x + Complex.FromPolarCoordinates(radius, angle)) * Complex.FromPolarCoordinates(1, -k * angle);
            }

            var expected = sum.Real / count / Math.Pow(radius, k);
            Assert.True(Math.Abs(jet.Coefficients[k] - expected) <= 1e-10 * Math.Max(1, Math.Abs(expected)),
                $"{name}, order {k}: {jet.Coefficients[k]} and {expected}");
        }
    }

    [Fact]
    public void SeveralDirections()
    {
        var x = Float64ScalarJet.FromRates(2, [1, 0]);
        var y = Float64ScalarJet.FromRates(3, [0, 1]);
        var f = x * x * y / (x + y);
        Assert.Equal((2 * 2 * 3 * 5 - 12) / 25d, f.Derivative(1), 14);
        Assert.Equal((4 * 5 - 12) / 25d, f.Derivative(2), 14);
        var angle = Float64ScalarJet.Atan2(y, x);
        Assert.Equal(-3 / 13d, angle.Derivative(1), 14);
        Assert.Equal(2 / 13d, angle.Derivative(2), 14);
    }

    [Fact]
    public void PointsWithoutDerivatives()
    {
        var zero = Float64ScalarJet.Variable(0);
        Assert.Throws<ArgumentException>(() => zero.Abs());
        Assert.Throws<ArgumentException>(() => zero.Sqrt());
        Assert.Throws<ArgumentException>(() => Float64ScalarJet.Atan2(zero, zero));
        Assert.Throws<ArgumentException>(() => zero + Float64ScalarJet.Variable(1, 1, 2));
        Assert.Equal(0, zero.Pow(3).Derivative());
    }
}

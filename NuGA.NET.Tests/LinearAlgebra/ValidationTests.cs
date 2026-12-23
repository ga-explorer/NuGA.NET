using NuGA.NET.LinearAlgebra.Validations;
using Xunit;

namespace NuGA.NET.Tests.LinearAlgebra;

/// <summary>
/// Runs the accuracy evaluators of LinearAlgebra with a few random problems, and checks that no operation of
/// LinearAlgebra fails or loses accuracy. Findings about the QuadraticSpaces contestants are ignored here.
/// </summary>
public class ValidationTests
{
    private static void Check(VectorProblemAccuracyEvaluator evaluator)
    {
        evaluator.Run();
        Assert.DoesNotContain(evaluator.Defects, defect => defect.Contains("/ LinearAlgebra"));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(6)]
    public void LinearMapsMatchReference(int n) => Check(new LinearMapAccuracyEvaluator(n, 60));

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void FixedSizeVectorsMatchReference(int n) => Check(new FixedSizeVectorAccuracyEvaluator(n, 100));

    [Fact]
    public void Rotations3DMatchReference() => Check(new Rotation3DAccuracyEvaluator(100));

    [Fact]
    public void SpatialGeometryMatchesReference() => Check(new SpatialGeometryAccuracyEvaluator(100));
}

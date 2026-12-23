namespace NuGA.NET;

/// <summary>
/// Reports results that are returned although they do not meet their contract to the usual tolerance, for example the
/// decomposition of a bivector that has no commuting real blades in its metric. Subscribe to <see cref="WarningRaised"/>
/// to log such results or to turn them into exceptions. Without a subscriber they are written to the trace listeners.
/// </summary>
public static class NumericalAccuracy
{
    /// <summary>
    /// Raised on the thread that computed the result, before the result is returned. An exception thrown by a handler
    /// reaches the caller of the computation.
    /// </summary>
    public static event Action<string>? WarningRaised;

    internal static void Warn(string message)
    {
        if (WarningRaised is { } handler)
            handler(message);
        else
            System.Diagnostics.Trace.TraceWarning(message);
    }
}

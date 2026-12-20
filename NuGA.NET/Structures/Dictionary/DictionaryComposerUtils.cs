using System.Runtime.CompilerServices;

namespace NuGA.NET.Structures.Dictionary;

public static class DictionaryComposerUtils
{
    public static Dictionary<int, TValue> AddValues<TValue>(this Dictionary<int, TValue> inputDictionary, IEnumerable<TValue> valueList, Func<TValue, bool> keepValue)
    {
        var index = 0;

        foreach (var value in valueList)
        {
            if (keepValue(value))
                inputDictionary.Add(index, value);

            index++;
        }

        return inputDictionary;
    }
    
    public static Dictionary<int, TValue> AddValues<TValue>(this Dictionary<int, TValue> inputDictionary, IEnumerable<TValue> valueList, Func<int, TValue, bool> keepValue)
    {
        var index = 0;

        foreach (var value in valueList)
        {
            if (keepValue(index, value))
                inputDictionary.Add(index, value);

            index++;
        }

        return inputDictionary;
    }
    
    public static Dictionary<TKey, TValue> AddValues<TKey, TValue>(this Dictionary<TKey, TValue> inputDictionary, IEnumerable<TValue> valueList, Func<TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping) where TKey : notnull
    {
        var index = 0;

        foreach (var value in valueList)
        {
            if (keepValue(value))
            {
                var key = indexToKeyMapping(index);

                inputDictionary.Add(key, value);
            }

            index++;
        }
        
        return inputDictionary;
    }
    
    public static Dictionary<TKey, TValue> AddValues<TKey, TValue>(this Dictionary<TKey, TValue> inputDictionary, IEnumerable<TValue> valueList, Func<int, TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping) where TKey : notnull
    {
        var index = 0;

        foreach (var value in valueList)
        {
            if (keepValue(index, value))
            {
                var key = indexToKeyMapping(index);

                inputDictionary.Add(key, value);
            }

            index++;
        }
        
        return inputDictionary;
    }

    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<int, TValue> ToDictionary<TValue>(this IEnumerable<TValue> valueList, Func<TValue, bool> keepValue)
    {
        return new Dictionary<int, TValue>().AddValues(valueList, keepValue);
    }
    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<int, TValue> ToDictionary<TValue>(this IEnumerable<TValue> valueList, Func<int, TValue, bool> keepValue)
    {
        return new Dictionary<int, TValue>().AddValues(valueList, keepValue);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<TKey, TValue> ToDictionary<TKey, TValue>(this IEnumerable<TValue> valueList, Func<TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping) where TKey : notnull
    {
        return new Dictionary<TKey, TValue>().AddValues(valueList, keepValue, indexToKeyMapping);
    }
    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<TKey, TValue> ToDictionary<TKey, TValue>(this IEnumerable<TValue> valueList, Func<TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping, IEqualityComparer<TKey> keyEqualityComparer) where TKey : notnull
    {
        return new Dictionary<TKey, TValue>(keyEqualityComparer).AddValues(valueList, keepValue, indexToKeyMapping);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<TKey, TValue> ToDictionary<TKey, TValue>(this IEnumerable<TValue> valueList, Func<int, TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping) where TKey : notnull
    {
        return new Dictionary<TKey, TValue>().AddValues(valueList, keepValue, indexToKeyMapping);
    }
    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<TKey, TValue> ToDictionary<TKey, TValue>(this IEnumerable<TValue> valueList, Func<int, TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping, IEqualityComparer<TKey> keyEqualityComparer) where TKey : notnull
    {
        return new Dictionary<TKey, TValue>(keyEqualityComparer).AddValues(valueList, keepValue, indexToKeyMapping);
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<int, TValue> ToSimpleDictionary<TValue>(this IEnumerable<TValue> valueList, Func<TValue, bool> keepValue)
    {
        return valueList
            .ToDictionary(keepValue)
            .ToSimpleDictionary();
    }
    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<int, TValue> ToSimpleDictionary<TValue>(this IEnumerable<TValue> valueList, Func<int, TValue, bool> keepValue)
    {
        return valueList
            .ToDictionary(keepValue)
            .ToSimpleDictionary();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<TKey, TValue> ToSimpleDictionary<TKey, TValue>(this IEnumerable<TValue> valueList, Func<TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping) 
        where TKey : IEquatable<TKey>
    {
        return valueList
            .ToDictionary(keepValue, indexToKeyMapping)
            .ToSimpleDictionary();
    }
    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<TKey, TValue> ToSimpleDictionary<TKey, TValue>(this IEnumerable<TValue> valueList, Func<int, TValue, bool> keepValue, Func<int, TKey> indexToKeyMapping) 
        where TKey : IEquatable<TKey>
    {
        return valueList
            .ToDictionary(keepValue, indexToKeyMapping)
            .ToSimpleDictionary();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<TKey, TValue> ToSimpleDictionary<TKey, TValue>(this IReadOnlyDictionary<TKey, TValue> inputDictionary) 
        where TKey : IEquatable<TKey>
    {
        return inputDictionary.Count switch
        {
            0 => inputDictionary is EmptyDictionary<TKey, TValue>
                ? inputDictionary
                : new EmptyDictionary<TKey, TValue>(),

            1 => inputDictionary is SingleItemDictionary<TKey, TValue>
                ? inputDictionary
                : new SingleItemDictionary<TKey, TValue>(
                    inputDictionary.First()
                ),

            _ => inputDictionary
        };
    }
}
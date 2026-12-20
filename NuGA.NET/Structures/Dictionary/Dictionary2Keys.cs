using System.Collections;

namespace NuGA.NET.Structures.Dictionary;

/// <inheritdoc />
/// <summary>
/// Implements a 2 key dictionary using Tuple structures for keys.
/// The type of both keys is the same
/// </summary>
/// <typeparam name="TKey"></typeparam>
/// <typeparam name="TValue"></typeparam>
public sealed class Dictionary2Keys<TKey, TValue> : IReadOnlyCollection<KeyValuePair<Tuple<TKey, TKey>, TValue>>
{
    private readonly Dictionary<Tuple<TKey, TKey>, TValue> _dictionary =
        new Dictionary<Tuple<TKey, TKey>, TValue>();


    public int Count => _dictionary.Count;

    public ICollection<Tuple<TKey, TKey>> Keys => _dictionary.Keys;

    public ICollection<TValue> Values => _dictionary.Values;

    public TValue this[TKey key1, TKey key2]
    {
        get => _dictionary[new Tuple<TKey, TKey>(key1, key2)];
        set => _dictionary[new Tuple<TKey, TKey>(key1, key2)] = value;
    }


    public Dictionary2Keys<TKey, TValue> Clear()
    {
        _dictionary.Clear();

        return this;
    }

    public Dictionary2Keys<TKey, TValue> Add(TKey key1, TKey key2, TValue value)
    {
        _dictionary.Add(new Tuple<TKey, TKey>(key1, key2), value);

        return this;
    }

    public bool TryGetValue(TKey key1, TKey key2, out TValue value)
    {
        return _dictionary.TryGetValue(new Tuple<TKey, TKey>(key1, key2), out value);
    }

    public bool Remove(TKey key1, TKey key2)
    {
        return _dictionary.Remove(new Tuple<TKey, TKey>(key1, key2));
    }

    public bool ContainsKey(TKey key1, TKey key2)
    {
        return _dictionary.ContainsKey(new Tuple<TKey, TKey>(key1, key2));
    }

    public IEnumerator<KeyValuePair<Tuple<TKey, TKey>, TValue>> GetEnumerator()
    {
        return _dictionary.GetEnumerator();
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        return _dictionary.GetEnumerator();
    }
}
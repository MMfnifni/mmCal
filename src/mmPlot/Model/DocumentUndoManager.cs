namespace mmPlot.Model;

// Undo/Redoは描画cacheではなく再生成可能なDocument定義だけを保持する。
// 1操作につき1snapshotをメモリに保存し，古い履歴から捨てる。
public sealed class DocumentHistorySnapshot
{
    public DocumentHistorySnapshot(
        MmpDocumentData document,
        IReadOnlyList<ulong> selectedObjectIds,
        string fingerprint)
    {
        Document = document;
        SelectedObjectIds = selectedObjectIds;
        Fingerprint = fingerprint;
    }

    public MmpDocumentData Document { get; }
    public IReadOnlyList<ulong> SelectedObjectIds { get; }
    public string Fingerprint { get; }
}

public sealed class DocumentUndoManager
{
    public const int DefaultCapacity = 50;

    private readonly int _capacity;
    private readonly List<DocumentHistorySnapshot> _undo = [];
    private readonly List<DocumentHistorySnapshot> _redo = [];

    public DocumentUndoManager(int capacity = DefaultCapacity)
    {
        if (capacity <= 0)
            throw new ArgumentOutOfRangeException(nameof(capacity));
        _capacity = capacity;
    }

    public int UndoCount => _undo.Count;
    public int RedoCount => _redo.Count;
    public bool CanUndo => _undo.Count != 0;
    public bool CanRedo => _redo.Count != 0;
    internal DocumentHistorySnapshot? UndoTarget => CanUndo ? _undo[^1] : null;
    internal DocumentHistorySnapshot? RedoTarget => CanRedo ? _redo[^1] : null;

    public void Clear()
    {
        _undo.Clear();
        _redo.Clear();
    }

    // before/afterのDocument内容が実際に異なる場合だけ履歴へ積む。
    // selectionは復元対象だが，selection変更だけではUndo履歴を作らない。
    public bool RecordChange(DocumentHistorySnapshot before, DocumentHistorySnapshot after)
    {
        if (string.Equals(before.Fingerprint, after.Fingerprint, StringComparison.Ordinal))
            return false;

        PushBounded(_undo, before);
        _redo.Clear();
        return true;
    }

    public bool TryUndo(DocumentHistorySnapshot current, out DocumentHistorySnapshot target)
    {
        if (_undo.Count == 0)
        {
            target = null!;
            return false;
        }

        target = PopLast(_undo);
        PushBounded(_redo, current);
        return true;
    }

    public bool TryRedo(DocumentHistorySnapshot current, out DocumentHistorySnapshot target)
    {
        if (_redo.Count == 0)
        {
            target = null!;
            return false;
        }

        target = PopLast(_redo);
        PushBounded(_undo, current);
        return true;
    }

    private void PushBounded(List<DocumentHistorySnapshot> stack, DocumentHistorySnapshot snapshot)
    {
        stack.Add(snapshot);
        if (stack.Count > _capacity)
            stack.RemoveRange(0, stack.Count - _capacity);
    }

    private static DocumentHistorySnapshot PopLast(List<DocumentHistorySnapshot> stack)
    {
        var index = stack.Count - 1;
        var value = stack[index];
        stack.RemoveAt(index);
        return value;
    }
}

using System.Text.Json;
using Valinor.Projects;

// One disposable work directory per call. The source project is never a save target.
const string Owner = "vortex";
const int Limit = 6 * 1024 * 1024;
static void Require(bool ok, string message)
{
    if (!ok) throw new InvalidDataException(message);
}
static object Describe(Document d) => new {
    id = d.Id, name = d.Name, format = d.Format, sequence = d.Sequence,
    bytes = d.Data.Bytes, digest = d.Data.Digest
};
try
{
    Require(args.Length >= 3, "Expected action, scratch folder and project.");
    string action = args[0], work = args[1], path = Path.GetFullPath(args[2]);
    Require(Path.GetExtension(path).Equals(".valinor", StringComparison.OrdinalIgnoreCase),
        "Choose a .valinor file.");
    using var session = action == "create"
        ? new ProjectSession(work, Guid.NewGuid(), Path.GetFileNameWithoutExtension(path))
        : ProjectSession.Open(work, path);
    var docs = session.State.Documents.Where(d => d.Owner == Owner).ToArray();
    if (action == "list")
    {
        Console.WriteLine(JsonSerializer.Serialize(docs.Select(Describe)));
        return 0;
    }
    if (action == "read")
    {
        var doc = docs.Single(d => d.Id == Guid.Parse(args[3]));
        Require(doc.Data.Bytes <= Limit, "Document is too large.");
        using var data = new MemoryStream();
        session.Store.CopyTo(doc.Data, data);
        Console.WriteLine(JsonSerializer.Serialize(new { format=doc.Format, data=data.ToArray() }));
        return 0;
    }
    Require(action is "create" or "add" or "revise", "Unknown command.");
    string destination = action == "create" ? path : Path.GetFullPath(args[3]);
    Require(!File.Exists(destination) && !Directory.Exists(destination), "Choose an unused destination.");
    string name = args[4], format = args[5];
    Require(format is "vortex.case/1" or "vortex.review/1" or "vortex.comparison/1"
        or "vortex.solid-comparison/1" or "vortex.katana-copy/1", "Unknown document format.");
    Document? prior = null;
    if (action == "revise")
    {
        prior = docs.Single(d => d.Id == Guid.Parse(args[6]));
        Require(prior.Format == format && prior.Sequence == long.Parse(args[7])
            && prior.Data.Digest.Equals(args[8], StringComparison.OrdinalIgnoreCase),
            "Stale revision or changed format. Inspect the latest project copy.");
        session.NameRevision("Before Vortex revision " + (prior.Sequence + 1));
    }
    using var payload = new MemoryStream();
    using var input = Console.OpenStandardInput();
    var buf = new byte[65536];
    for (int count; (count = input.Read(buf, 0, buf.Length)) != 0;)
    {
        Require(payload.Length + count <= Limit, "Document is too large.");
        payload.Write(buf, 0, count);
    }
    payload.Position = 0;
    var dataRef = session.Store.Put(payload);
    var next = new Document(prior?.Id ?? Guid.NewGuid(), prior?.Name ?? name, Owner, format,
        "Vortex " + args[9], checked((prior?.Sequence ?? 0) + 1), dataRef);
    session.Edit(s => s with {
        Documents = prior == null ? [..s.Documents, next]
            : s.Documents.Select(d => d.Id == next.Id ? next : d).ToArray()
    });
    session.Save(destination);
    Console.WriteLine(JsonSerializer.Serialize(Describe(next)));
    return 0;
}
catch (Exception e)
{
    Console.Error.WriteLine(e.Message);
    return 1;
}

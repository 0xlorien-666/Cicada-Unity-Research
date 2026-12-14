#!/usr/bin/env python3
"""Read-only exact-byte audit of nested ZIP members against a committed Git tree."""
import argparse, csv, hashlib, io, json, pathlib, subprocess, zipfile
from collections import Counter

def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])
def blob_id(data, algorithm):
    return hashlib.new(algorithm, b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
def scan(z, label, depth=0):
    if depth > 6:
        raise ValueError("nested archive depth exceeds limit")
    for info in z.infolist():
        if info.is_dir():
            continue
        if info.file_size > 128 * 1024 * 1024:
            raise ValueError("oversized member: " + info.filename)
        p = pathlib.PurePosixPath(info.filename)
        if p.is_absolute() or ".." in p.parts or "\\" in info.filename:
            raise ValueError("unsafe member path: " + info.filename)
        data = z.read(info)
        path = label + "!/" + info.filename
        yield path, data
        if info.filename.lower().endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(data)) as nested:
                yield from scan(nested, path, depth+1)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=pathlib.Path, required=True)
    p.add_argument("--ref", default="HEAD")
    p.add_argument("--output", type=pathlib.Path, required=True)
    p.add_argument("archives", nargs="+", type=pathlib.Path)
    a = p.parse_args()
    algorithm = git(a.repo, "rev-parse", "--show-object-format").decode().strip()
    head = git(a.repo, "rev-parse", a.ref).decode().strip()
    known = {}
    for record in git(a.repo, "ls-tree", "-r", "-z", head).split(b"\0"):
        if not record:
            continue
        meta, path = record.split(b"\t", 1)
        mode, typ, oid = meta.decode().split()
        if typ == "blob":
            known.setdefault(oid, []).append(path.decode("utf-8", "surrogateescape"))
    by_hash = {}
    with a.output.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sha256", "git_blob_id", "bytes", "archive_member_path", "status", "matching_paths"])
        for archive in a.archives:
            with zipfile.ZipFile(archive) as z:
                for path, data in scan(z, archive.name):
                    sha = hashlib.sha256(data).hexdigest()
                    oid = blob_id(data, algorithm)
                    status = "exact_git_match" if oid in known else "absent_from_tree"
                    by_hash[sha] = status
                    w.writerow([sha, oid, len(data), path, status, json.dumps(known.get(oid, []))])
    print(json.dumps({"commit": head, "object_format": algorithm, "unique_members": len(by_hash),
                      "counts": dict(Counter(by_hash.values()))}, indent=2))
if __name__ == "__main__":
    main()

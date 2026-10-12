"""Ligand sources: URL lists, AWS / HTTPS mirrors, bundles (pydock.util.streaming)."""
import gzip
import io
import tarfile

import pytest

from pydock.util import streaming

DB2 = "M a\nA 1\nE\nM b\nA 1\nE\nM c\nA 1\nE\n"

SCRIPT = """\
#!/bin/bash
curl --remote-time --fail --create-dirs -o H10/H10P170-J-gaaaaa.db2.tgz https://files.docking.org/zinc22/zinc-22g/H10/H10P170/a/H10P170-J-gaaaaa.db2.tgz
wget -O x.db2.gz http://files.docking.org/3D/DC/ADRO/DCADRO.xpb.db2.gz
Invoke-WebRequest -Uri "https://example.org/ligands/set.tgz" -OutFile set.tgz
aws s3 cp s3://zinc3d/zinc-22d/H10/H10M000/a/H10M000-K-daaaaa.db2.tgz .
https://example.org/not-a-ligand-file.html
"""


def test_urls_from_text():
    assert streaming.urls_from_text(SCRIPT) == [
        "https://files.docking.org/zinc22/zinc-22g/H10/H10P170/a/H10P170-J-gaaaaa.db2.tgz",
        "http://files.docking.org/3D/DC/ADRO/DCADRO.xpb.db2.gz",
        "https://example.org/ligands/set.tgz",
        "s3://zinc3d/zinc-22d/H10/H10M000/a/H10M000-K-daaaaa.db2.tgz",
    ]


def test_aws_and_https_mirrors():
    s3 = "s3://zinc3d/zinc-22g/H10/H10P170/a/H10P170-J-gaaaaa.db2.tgz"
    https = "https://files.docking.org/zinc22/zinc-22g/H10/H10P170/a/H10P170-J-gaaaaa.db2.tgz"
    assert streaming.to_source(s3, "https") == https and streaming.to_source(https, "aws") == s3
    assert streaming.to_source("http://files.docking.org/3D/DC/ADRO/DCADRO.xpb.db2.gz", "aws") == \
        "s3://zinc3d/tranches/DC/ADRO/DCADRO.xpb.db2.gz"
    assert streaming.to_source("https://example.org/a.db2.gz", "aws") == "https://example.org/a.db2.gz"
    assert streaming.to_https(s3) == "https://zinc3d.s3.amazonaws.com/zinc-22g/H10/H10P170/a/H10P170-J-gaaaaa.db2.tgz"


def test_read_sources(tmp_path):
    (tmp_path / "ligands").mkdir()
    for name in ("b.db2", "a.db2.gz", "notes.txt"):
        (tmp_path / "ligands" / name).write_text("x")
    (tmp_path / "list.txt").write_text("ligands/a.db2.gz\n# comment\nligands/b.db2\n")
    (tmp_path / "script.sh").write_text(SCRIPT)
    assert streaming.read_sources([tmp_path / "ligands"]) == [str(tmp_path / "ligands" / n) for n in ("a.db2.gz", "b.db2")]
    assert streaming.read_sources([tmp_path / "list.txt"]) == [str(tmp_path / "ligands" / n) for n in ("a.db2.gz", "b.db2")]
    assert len(streaming.read_sources([tmp_path / "script.sh", tmp_path / "script.sh"])) == 4  # (no repeats)
    with pytest.raises(FileNotFoundError):
        streaming.read_sources([tmp_path / "missing.db2"])


def test_bundles_and_pieces(tmp_path):
    archive = tmp_path / "H17P200-N-xaa.db2.tgz"
    with tarfile.open(archive, "w:gz") as tar:
        for name in ("H17/x/one.db2", "H17/x/two.db2", "H17/x/readme"):
            data = DB2.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    fetched = streaming.fetch(str(archive), tmp_path / "work")
    files = [path for path, _ in fetched]
    assert [f.name for f in files] == ["one.db2", "two.db2"] and archive.exists()
    assert [label for _, label in fetched] == ["H17P200-N-xaa/one.db2", "H17P200-N-xaa/two.db2"]
    assert streaming.fetch(str(files[0]), tmp_path / "work") == [(files[0], str(files[0]))]

    pieces = streaming.split_db2(files[0], tmp_path / "pieces", 2)
    assert [gzip.open(p, "rt").read() for p in pieces] == ["M a\nA 1\nE\nM b\nA 1\nE\n", "M c\nA 1\nE\n"]


def test_is_archive(tmp_path):
    # URLs are judged by name: nothing is opened (a ZINC20 .db2.gz URL used to raise FileNotFoundError)
    assert not streaming.is_archive("https://files.docking.org/3D/DC/ADRO/DCADRO.xpb.db2.gz")
    assert not streaming.is_archive("s3://zinc3d/tranches/DC/ADRO/DCADRO.xpb.db2.gz")
    assert streaming.is_archive("s3://zinc3d/zinc-22d/H10/H10M000/a/H10M000-K-daaaaa.db2.tgz")
    # a local .db2.gz is looked into: some are really .db2.tgz
    plain, disguised = tmp_path / "plain.db2.gz", tmp_path / "disguised.db2.gz"
    plain.write_bytes(gzip.compress(DB2.encode()))
    with tarfile.open(disguised, "w:gz") as tar:
        info = tarfile.TarInfo("one.db2")
        info.size = len(DB2)
        tar.addfile(info, io.BytesIO(DB2.encode()))
    assert not streaming.is_archive(plain) and streaming.is_archive(disguised)


def test_download_retries_truncated(tmp_path, monkeypatch):
    # a server closing the connection early ends the read without an error: the size must be checked
    data = gzip.compress(DB2.encode())
    sent = []

    class Response(io.BytesIO):
        headers = {"Content-Length": str(len(data))}

    def urlopen(request, timeout):
        sent.append(request.full_url)
        return Response(data[:10] if len(sent) == 1 else data)  # (cut short the first time)

    monkeypatch.setattr(streaming.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(streaming.time, "sleep", lambda _: None)
    path = streaming.download("https://example.org/a.db2.gz", tmp_path / "a.db2.gz")
    assert len(sent) == 2 and path.read_bytes() == data and not (tmp_path / "a.db2.gz.part").exists()

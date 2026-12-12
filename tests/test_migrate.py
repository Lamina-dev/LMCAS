"""Exercise the installed-style offline command, without legacy libraries."""

import pathlib
import subprocess
import sys
import tempfile


def run(command, *arguments):
    return subprocess.run([command, *map(str, arguments)], capture_output=True, check=False)


def old(*fields):
    encoded = [field.encode() for field in fields]
    return b"LMCAS_EXPR/1\n" + b"".join(str(len(field)).encode() + b":" + field + b"," for field in encoded)


def main():
    command, fixture_directory = sys.argv[1:]
    fixtures = pathlib.Path(fixture_directory)
    with tempfile.TemporaryDirectory(prefix="lmcas-migration-") as directory:
        root = pathlib.Path(directory)
        original = (fixtures / "stored.expr").read_bytes()
        source = root / "source.expr"
        source.write_bytes(original)
        envelope = root / "converted.migration"
        result = run(command, source, envelope)
        assert result.returncode == 0, result.stderr
        assert source.read_bytes() == original
        assert original in envelope.read_bytes()
        assert envelope.read_bytes().startswith(b"LMCAS-MIGRATION/3\n")
        extracted = root / "converted.graph"
        result = run(command, "--extract", envelope, extracted)
        assert result.returncode == 0, result.stderr
        assert extracted.read_bytes().startswith(b"LMCAS-GRAPH/1;")
        saved = envelope.read_bytes()
        result = run(command, source, envelope)
        assert result.returncode == 3, result.stderr
        assert envelope.read_bytes() == saved
        result = run(command, source, source)
        assert result.returncode == 3, result.stderr
        assert source.read_bytes() == original
        assert not list(root.glob("*.migration-tmp"))

        name = "x" * (1_048_576 + 1)
        large_bytes = old("symbol", name)
        large_source = root / "large.expr"
        large_source.write_bytes(large_bytes)
        large_envelope = root / "large.migration"
        result = run(command, large_source, large_envelope)
        assert result.returncode == 0, result.stderr
        assert large_source.read_bytes() == large_bytes
        assert large_bytes in large_envelope.read_bytes()
        large_graph = root / "large.graph"
        result = run(command, "--extract", large_envelope, large_graph)
        assert result.returncode == 0, result.stderr
        node = b"1:S" + str(len(name)).encode() + b":" + name.encode()
        expected = b"LMCAS-GRAPH/1;1:1" + str(len(node)).encode() + b":" + node + b"1:0"
        assert large_graph.read_bytes() == expected

        for name, data, code in [
            ("truncated", original[:-1], b"CorruptEncoding"),
            ("conditional", (fixtures / "conditional.assumptions").read_bytes(), b"InvalidArgument"),
            ("bad-scope", b"SCOPE 2\nEND\n", b"CorruptEncoding"),
            ("empty-piecewise", (fixtures / "empty-piecewise.expr").read_bytes(), b"CorruptEncoding"),
            ("indefinite", (fixtures / "indefinite.expr").read_bytes(), b"needs-disambiguation"),
            ("bounded", (fixtures / "bounded.assumptions").read_bytes(), b"needs-disambiguation"),
        ]:
            source.write_bytes(data)
            destination = root / name
            result = run(command, source, destination)
            assert result.returncode == 1 and code in result.stderr, result.stderr
            assert source.read_bytes() == data
            assert not destination.exists()
            assert not pathlib.Path(str(destination) + ".migration-tmp").exists()
        source.write_bytes(original)
        occupied = pathlib.Path(str(root / "occupied") + ".migration-tmp")
        occupied.write_bytes(b"belongs to another process")
        result = run(command, source, root / "occupied")
        assert result.returncode == 3
        assert occupied.read_bytes() == b"belongs to another process"
        assert not (root / "occupied").exists()

        indefinite = root / "indefinite.expr"
        indefinite_bytes = (fixtures / "indefinite.expr").read_bytes()
        indefinite.write_bytes(indefinite_bytes)
        for domain in ("real", "complex"):
            destination = root / (domain + ".migration")
            basis = "caller chose " + domain + " calculus"
            result = run(command, "--indefinite-domain", domain, "--basis", basis, indefinite, destination)
            assert result.returncode == 0, result.stderr
            assert indefinite.read_bytes() == indefinite_bytes
            assert basis.encode() in destination.read_bytes()
            graph = root / (domain + ".graph")
            result = run(command, "--extract", destination, graph)
            assert result.returncode == 0, result.stderr
            assert b"1:O1:x" in graph.read_bytes()
            assert domain.encode() in graph.read_bytes()
        missing_basis = run(command, "--indefinite-domain", "real", indefinite, root / "no-basis")
        assert missing_basis.returncode == 1 and not (root / "no-basis").exists()

        batch = root / "batch"
        batch.mkdir()
        result = run(command, "--indefinite-domain", "real", "--basis", "explicit batch selection",
                     "--batch", batch, indefinite, source)
        assert result.returncode == 0, result.stderr
        assert {path.name for path in batch.iterdir()} == {"indefinite.expr.migration", "source.expr.migration"}
        assert indefinite_bytes in (batch / "indefinite.expr.migration").read_bytes()
        assert original in (batch / "source.expr.migration").read_bytes()
        failed_batch = root / "failed-batch"
        failed_batch.mkdir()
        broken = root / "broken.expr"
        broken.write_bytes(original[:-1])
        result = run(command, "--indefinite-domain", "complex", "--basis", "explicit batch selection",
                     "--batch", failed_batch, indefinite, broken)
        assert result.returncode == 1 and not list(failed_batch.iterdir())
        assert indefinite.read_bytes() == indefinite_bytes and broken.read_bytes() == original[:-1]

        outside = root / "outside.expr"
        inside = root / "inside.expr"
        outside.write_bytes(old("call", "P", "0"))
        inside.write_bytes(old("quantifier", "forall", "x", "set", "1", "integer", "1", "call", "P", "0"))
        for mapped in (False, True):
            destination = root / ("mapped" if mapped else "scalar")
            destination.mkdir()
            selection = ["--value-function", "P", "0", "--basis", "caller declared P/0 general-valued"] if mapped else []
            result = run(command, *selection, "--batch", destination, outside, inside)
            assert result.returncode == 0, result.stderr
            for name in ("outside.expr", "inside.expr"):
                graph = destination / (name + ".graph")
                result = run(command, "--extract", destination / (name + ".migration"), graph)
                assert result.returncode == 0, result.stderr
                assert (b"1:u1:P1:0" if mapped else b"1:U1:P1:0") in graph.read_bytes()

        symbol = root / "symbol.expr"
        domain = root / "domain.expr"
        symbol.write_bytes(old("symbol", "D"))
        domain.write_bytes(old("set_builder", "x", "symbol", "D", "relation", "eq", "symbol", "x", "integer", "1"))
        value_batch = root / "value-symbols"
        value_batch.mkdir()
        result = run(command, "--batch", value_batch, symbol, domain)
        assert result.returncode == 1 and b"needs-disambiguation" in result.stderr
        assert not list(value_batch.iterdir())
        result = run(command, "--value-symbol", "D", "--basis", "source declares D as a set",
                     "--batch", value_batch, symbol, domain)
        assert result.returncode == 0, result.stderr
        for name in ("symbol.expr", "domain.expr"):
            graph = value_batch / (name + ".graph")
            result = run(command, "--extract", value_batch / (name + ".migration"), graph)
            assert result.returncode == 0, result.stderr
            assert b"1:s1:D" in graph.read_bytes()

        bounded = root / "bounded.assumptions"
        bounded_bytes = (fixtures / "bounded.assumptions").read_bytes()
        bounded.write_bytes(bounded_bytes)
        for origin in ("declared", "finite-derived"):
            destination = root / ("bounded-" + origin + ".migration")
            basis = "source audit identifies Bounded origin as " + origin
            result = run(command, "--property-origin", "declared", "--bounded-origin", origin,
                         "--basis", basis, bounded, destination)
            assert result.returncode == 0, result.stderr
            assert bounded_bytes in destination.read_bytes() and basis.encode() in destination.read_bytes()
            assert origin.encode() in destination.read_bytes()
            payload = root / ("bounded-" + origin + ".assumptions")
            result = run(command, "--extract", destination, payload)
            assert result.returncode == 0, result.stderr
            assert payload.read_bytes().startswith(b"LMCAS-ASSUMPTIONS/2")
            assert (b"Bounded" in payload.read_bytes()) == (origin == "declared")
        destination = root / "bounded-unproved"
        result = run(command, "--property-origin", "declared", "--bounded-origin", "derived",
                     "--basis", "test proof requirement", bounded, destination)
        assert result.returncode == 1 and b"needs-disambiguation" in result.stderr
        assert not destination.exists() and bounded.read_bytes() == bounded_bytes
        destination = root / "bounded-no-basis"
        result = run(command, "--property-origin", "declared", bounded, destination)
        assert result.returncode == 1 and not destination.exists()
        destination = root / "bounded-override.migration"
        result = run(command, "--property-origin", "declared", "--bounded-origin", "finite-derived",
                     "--fact-origin", "0", "x", "Bounded", "declared",
                     "--basis", "source author confirms x was separately declared Bounded", bounded, destination)
        assert result.returncode == 0, result.stderr
        payload = root / "bounded-override.assumptions"
        result = run(command, "--extract", destination, payload)
        assert result.returncode == 0 and b"Bounded" in payload.read_bytes(), result.stderr
        stale = root / "stale.assumptions"
        stale_bytes = b"SCOPE 0\nBOUNDED x Bounded\nEND\n"
        stale.write_bytes(stale_bytes)
        origin_batch = root / "origin-batch"
        origin_batch.mkdir()
        result = run(command, "--property-origin", "declared", "--bounded-origin", "finite-derived",
                     "--basis", "historical audit: Bounded came from Finite; stale record later cleared Finite",
                     "--batch", origin_batch, bounded, stale)
        assert result.returncode == 0, result.stderr
        assert {path.name for path in origin_batch.iterdir()} == {"bounded.assumptions.migration", "stale.assumptions.migration"}
        assert bounded.read_bytes() == bounded_bytes and stale.read_bytes() == stale_bytes
        unresolved_batch = root / "unresolved-origin-batch"
        unresolved_batch.mkdir()
        result = run(command, "--batch", unresolved_batch, source, bounded)
        assert result.returncode == 1 and b"needs-disambiguation" in result.stderr
        assert not list(unresolved_batch.iterdir())


if __name__ == "__main__":
    main()

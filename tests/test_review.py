import random
import csv
import pytest
from mtscout.cli import main
from mtscout.reference import revcomp, load
from mtscout.review import statistics, targets, table


def test_reads(tmp_path):
    rng = random.Random(37)
    seq = "".join(rng.choices("ACGT", k=3000))
    seq = seq[:999] + "ACCCCCCG" + seq[1007:]
    ref = tmp_path / "ref.fa"
    ref.write_text(">circular\n" + seq + "\n")
    pos = 950
    alt = next(x for x in "ACGT" if x != seq[pos])
    q = tmp_path / "targets"
    q.write_text(
        f"m.{pos + 1}{seq[pos]}>{alt}\nm.1002del\nm.2000{seq[1999]}>"
        + ("T" if seq[1999] != "T" else "A")
        + "\n"
    )
    wt = seq[900:1050]
    mutant = wt[:50] + alt + wt[51:102] + wt[103:]
    for k, reads in enumerate(
        [[wt, mutant, mutant, wt], [wt, mutant, mutant, mutant]], 1
    ):
        with (tmp_path / f"r{k}.fq").open("w") as f:
            for i, s in enumerate(reads):
                s = revcomp(s) if k == 2 else s
                f.write(f"@x{i} {k}:N:0:ACGT\n{s}\n+\n" + "I" * len(s) + "\n")
    sheet = tmp_path / "samples.csv"
    sheet.write_text("sample,r1,r2\nexample,r1.fq,r2.fq\n")
    out = tmp_path / "out"
    args = [
        "review",
        "--samples",
        str(sheet),
        "--targets",
        str(q),
        "--reference",
        str(ref),
        "--min-depth",
        "1",
        "-o",
        str(out),
    ]
    main(args)
    with (out / "evidence.tsv").open() as f:
        a, b, c = list(csv.DictReader(f, delimiter="\t"))
    for r in (a, b):
        assert (r["depth"], r["alt"], r["conflicts"], r["paired_alt"]) == (
            "3",
            "2",
            "1",
            "2",
        )
        assert float(r["distinct"]) == 50 and float(r["indexed"]) == pytest.approx(
            200 / 3
        )
    assert c["AF"] == ""
    with pytest.raises(SystemExit):
        main(args)
    q.write_text(f"m.{pos + 1}{alt}>{seq[pos]}")
    with pytest.raises(ValueError):
        targets(q, load(custom=str(ref)))


def test_groups():
    data = []
    for i in range(6):
        data.append(
            dict(
                group=str(i // 3),
                variant="test",
                AF=i,
                strict=i,
                paired=i,
                distinct=i,
                indexed=None,
            )
        )
    tests = statistics(data, "0")
    assert len(tests) == 4
    assert all(
        t["exact_q"] == pytest.approx(0.1) and t["welch_q"] < 0.05 for t in tests
    )


def test_compare(tmp_path):
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import SeqFeature, SimpleLocation

    for i in range(2):
        r = SeqRecord(
            Seq("GCT" * 30), id=f"ref{i}", annotations={"molecule_type": "DNA"}
        )
        r.features = [
            SeqFeature(
                SimpleLocation(0, 90),
                type="CDS",
                qualifiers={"translation": ["A" * 30], "product": ["test"]},
            )
        ]
        SeqIO.write(r, tmp_path / f"{i}.gb", "genbank")
    (tmp_path / "t").write_text("m.5C>T\nm.8C>T")
    (tmp_path / "c").write_text(
        "description\nAnimal,sample_name,ref_num,ref,mutated_base\nx,a,5,C,T\nx,b,5,C,T\ny,c,8,C,G\n"
    )
    ref = str(tmp_path / "0.gb")
    main(
        [
            "review",
            "--reference",
            ref,
            "--targets",
            str(tmp_path / "t"),
            "--panel",
            str(tmp_path / "1.gb"),
            "--cohort",
            str(tmp_path / "c"),
            "--cohort-reference",
            ref,
            "-o",
            str(tmp_path / "out"),
        ]
    )

    def read(n):
        with (tmp_path / "out" / n).open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    a, b = read("published.tsv")
    assert a["animals"] == "1" and a["samples"] == "2" and b["status"] == "unlisted"
    assert read("conservation.tsv")[0]["reference_pct"] == "100.0"

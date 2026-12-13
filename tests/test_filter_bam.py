import pathlib
import sys

import pysam
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from mtrac import filter_bam  # noqa: E402


class Collector:
    """Stand-in for an output AlignmentFile: collects written records."""

    def __init__(self):
        self.records = []

    def write(self, record):
        self.records.append(record)


@pytest.fixture
def header():
    return pysam.AlignmentHeader.from_dict(
        {'HD': {'VN': '1.6'}, 'SQ': [{'SN': 'chr', 'LN': 10000}]})


def make_record(header, name, cigar, nm, unmapped=False):
    rec = pysam.AlignedSegment(header)
    rec.query_name = name
    rec.reference_id = 0
    rec.reference_start = 100
    if unmapped:
        rec.flag = 4
        rec.query_sequence = 'A' * 30
        return rec
    rec.cigarstring = cigar
    rec.query_sequence = 'A' * rec.infer_query_length()
    rec.set_tag('NM', nm)
    return rec


@pytest.fixture
def records(header):
    return [
        make_record(header, 'perfect30', '30M', 0),
        make_record(header, 'mm1_30', '30M', 1),
        make_record(header, 'clipped', '20M10S', 0),
        make_record(header, 'unmapped', None, 0, unmapped=True),
        make_record(header, 'perfect100', '100M', 0),
    ]


def run(records, **kwargs):
    out = Collector()
    total, kept = filter_bam(iter(records), out, **kwargs)
    return total, kept, [r.query_name for r in out.records]


def test_defaults_drop_all_30bp(records):
    total, kept, names = run(records)
    assert total == 5
    assert names == ['perfect100']
    assert kept == 1


def test_short_read_thresholds(records):
    _, _, names = run(records, minlength=25)
    # 1 mismatch in 30 bp = 96.67% < 97; 20M10S fails length and qcov
    assert names == ['perfect30', 'perfect100']


def test_short_read_thresholds_relaxed_identity(records):
    _, _, names = run(records, minlength=25, min_perc_id=96.0)
    assert names == ['perfect30', 'mm1_30', 'perfect100']


def test_qcov(records):
    # 20M10S has 66.7% query coverage; passes only if min_qcov is lowered
    _, _, names = run(records, minlength=20, min_qcov=60.0)
    assert 'clipped' in names
    _, _, names = run(records, minlength=20)
    assert 'clipped' not in names


def test_tags_written(records):
    out = Collector()
    filter_bam(iter(records), out, minlength=25)
    rec = out.records[0]
    assert rec.get_tag('al') == 30
    assert rec.get_tag('id') == pytest.approx(100.0)
    assert rec.get_tag('qc') == pytest.approx(100.0)

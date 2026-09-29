"""ZINC22 queries (pydock.util.zinc). The query itself needs the internet (marked `network`)."""
import pytest

from pydock.util import zinc


def test_logp_bins():
    assert zinc.logp_bin_range("P200") == (2.0, 2.1)
    assert zinc.logp_bin_range("P500") == (5.0, 6.0)
    assert zinc.logp_bin_range("M000") == (-1.0, 0.0)
    assert zinc.logp_bin_range("M100") == (-2.0, -1.0)


def test_charges_and_hac():
    assert zinc._charges([-1, "0", "O"]) == {"M", "N", "O"}
    assert zinc._charges(None) == set("JKLMNOPQR")
    with pytest.raises(ValueError):
        zinc._charges([5])
    assert list(zinc._hac_range((17, 19))) == [17, 18, 19] and list(zinc._hac_range(17)) == [17]


@pytest.mark.network
def test_query_one_tranche():
    q = zinc.query(hac=17, logp=(2, 2), charge=-2, layers="x")
    assert q.urls == ["s3://zinc3d/zinc-22x/H17/H17P200/a/H17P200-L-xaa.db2.tgz"]
    assert q.bytes == 2_702_018 and q.molecules > 100
    https = zinc.query(hac=17, logp=(2, 2), charge=-2, layers="x", source="https")
    assert https.urls == ["https://files.docking.org/zinc22/zinc-22x/H17/H17P200/a/H17P200-L-xaa.db2.tgz"]

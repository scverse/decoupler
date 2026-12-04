import pandas as pd
import pytest
import scipy.sparse as sps

import decoupler as dc


def test_return(
    adata,
    net,
):
    mth = dc.mt.ulm
    adata = adata[:4].copy()
    adata.X[:, 0] = 0.0
    es, pv = mth(data=adata.to_df(), net=net, tmin=0)
    r = dc.mt._run._return(name=mth.name, data=adata, es=es, pv=pv)
    assert r is None
    r = dc.mt._run._return(name=mth.name, data=adata.to_df(), es=es, pv=pv)
    assert isinstance(r, tuple)
    assert isinstance(r[0], pd.DataFrame)
    assert isinstance(r[1], pd.DataFrame)


def test_map_gene_symbols(adata):
    features = adata.var_names
    symbols = pd.Series(
        [f"symbol_{feature}" for feature in features],
        index=features,
    )
    symbols.iloc[1] = symbols.iloc[0]
    symbols.iloc[2] = features[0]
    adata.var["symbols"] = symbols
    net = pd.DataFrame(
        {
            "source": ["source1", "source2", "source3"],
            "target": [symbols.iloc[0], features[0], "not_found"],
        }
    )

    mapped = dc.pp.anndata._map_gene_symbols(net, adata, "symbols")

    assert mapped["target"].tolist() == [features[0], features[0], "not_found"]
    assert net["target"].tolist() == [symbols.iloc[0], features[0], "not_found"]


@pytest.mark.parametrize(
    "mth,bsize",
    [
        [dc.mt.zscore, 2],
        [dc.mt.ora, 2],
        [dc.mt.gsva, 250_000],
    ],
)
def test_run(
    adata,
    net,
    mth,
    bsize,
):
    sdata = adata.copy()
    sdata.X = sps.csr_matrix(sdata.X)
    des, dpv = dc.mt._run._run(
        name=mth.name,
        func=mth.func,
        adj=mth.adj,
        test=mth.test,
        data=adata.to_df(),
        net=net,
        tmin=0,
    )
    ses, spv = dc.mt._run._run(
        name=mth.name,
        func=mth.func,
        adj=mth.adj,
        test=mth.test,
        data=sdata.to_df(),
        net=net,
        tmin=0,
    )
    assert (des.values == ses.values).all()

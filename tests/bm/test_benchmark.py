import pandas as pd
import pytest
import scipy.sparse as sps

import decoupler as dc


@pytest.mark.parametrize(
    "metrics,groupby,runby,sfilt,thr,emin,mnet",
    [
        ["auc", None, "expr", False, 0.05, 5, False],
        ["auc", None, "expr", True, 0.05, 5, False],
        [["auc"], None, "expr", False, 0.05, 5, False],
        [["auc", "fscore"], "group", "expr", False, 0.05, 5, False],
        [["auc", "fscore", "qrank"], None, "source", False, 0.05, 2, False],
        [["auc", "fscore", "qrank"], "class", "source", False, 0.05, 1, False],
        [["auc", "fscore", "qrank"], "bm_group", "expr", True, 0.05, 5, False],
        [["auc", "fscore", "qrank"], "source", "expr", True, 0.05, 5, False],
    ],
)
def test_benchmark(
    bdata,
    net,
    metrics,
    groupby,
    runby,
    sfilt,
    thr,
    emin,
    mnet,
    rng,
):
    dc.mt.ulm(data=bdata, net=net, tmin=0)
    if mnet:
        net = {"w_net": net, "unw_net": net.drop(columns=["weight"])}
        bdata = bdata.copy()
        bdata.obs["source"] = rng.choice(["x", "y", "z"], size=bdata.n_obs, replace=True)
        bdata.X = sps.csr_matrix(bdata.X)
    df = dc.bm.benchmark(
        adata=bdata,
        net=net,
        metrics=metrics,
        groupby=groupby,
        runby=runby,
        sfilt=sfilt,
        thr=thr,
        emin=emin,
        kws_decouple={"cons": True, "tmin": 3, "methods": ["ulm", "zscore", "aucell"]},
        verbose=True,
    )
    assert isinstance(df, pd.DataFrame)
    cols = {"method", "metric", "score"}
    assert cols.issubset(df.columns)
    hdf = dc.bm.metric.hmean(df, metrics=metrics)
    assert isinstance(hdf, pd.DataFrame)


@pytest.mark.parametrize("multiple_networks", [False, True])
def test_benchmark_gene_symbols(bdata, net, multiple_networks):
    symbol_bdata = bdata.copy()
    symbol_bdata.var["symbols"] = [f"symbol_{feature}" for feature in bdata.var_names]
    symbol_net = net.copy()
    symbol_net["target"] = symbol_net["target"].map(
        dict(zip(bdata.var_names, symbol_bdata.var["symbols"], strict=True))
    )
    if multiple_networks:
        net = {"net": net.copy()}
        symbol_net = {"net": symbol_net}
    kwargs = {
        "metrics": "auc",
        "runby": "expr",
        "emin": 5,
        "kws_decouple": {"tmin": 3, "methods": ["ulm"]},
    }

    expected = dc.bm.benchmark(adata=bdata.copy(), net=net, **kwargs)
    actual = dc.bm.benchmark(
        adata=symbol_bdata,
        net=symbol_net,
        kws_decouple={"tmin": 3, "methods": ["ulm"], "gene_symbols": "symbols"},
        metrics="auc",
        runby="expr",
        emin=5,
    )

    pd.testing.assert_frame_equal(expected, actual)

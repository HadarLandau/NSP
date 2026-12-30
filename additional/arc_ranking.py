"""Finest-grid rank statistic for the same perturbation and draws as in Table S1."""
from referee_checks import METHODS, np, points, pyramid, radial_ls, save
from scipy.stats import rankdata

def arc_auc(d):
    # Only the odd sites in zero-based numbering have nontrivial exact details.
    # Use those same sites for the circle fit. One-based labels are 2, 4, ..., 256.
    scores = np.linalg.norm(d[:, 1::2, :], axis=-1)
    i = np.arange(2, 257, 2)
    inside = (i >= 65) & (i <= 128)
    p, q = inside.sum(), (~inside).sum()
    assert scores.shape[1] == p + q and (p, q) == (32, 96)
    ranks = rankdata(scores, axis=1, method="average")
    auc = (ranks[:, inside].sum(1) - p*(p+1)/2) / (p*q)
    # Check via pairwise comparisons, giving half credit for a tie.
    diff = scores[:, inside, None] - scores[:, None, ~inside]
    pairwise = ((diff > 0).mean((1, 2)) + .5*(diff == 0).mean((1, 2)))
    np.testing.assert_allclose(auc, pairwise, atol=1e-15, rtol=0)
    return auc

def main():
    x = points()[None]
    noise = np.random.default_rng(4032).standard_normal((500, 256, 2))
    out = []
    for sd in (0, 1e-4, 1e-3):
        data = x + sd*(noise if sd else noise[:1])
        for s in (*METHODS, 'LS_radial'):
            d = radial_ls(data) if s == 'LS_radial' else pyramid(data, s, 4)[1][4]
            a = arc_auc(d)
            out.append([s, sd, len(data), a.mean(), a.std(ddof=1) if sd else '',
                        np.quantile(a, .05), np.quantile(a, .95)])
            print(s, sd, '%.6f'%a.mean())
    save('arc_ranking.csv','method sigma replications mean_auc sample_sd p05 p95',out)

if __name__ == '__main__':
    main()

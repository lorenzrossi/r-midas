"""Bias-variance split of the forecast errors (error_split_step1.md).

Reads r-midas/r_pipeline/midas_codes/results_split/split_{point,density}_<cc>.csv, written by
midas_codes/error_split.R (no re-estimation), and writes
  tables_v3/tab_split_point.tex      main text: h = 7, 28; point split (EUR) by sub-period + transformed scale
  tables_v3/tab_split_dens.tex       main text: h = 7, 28; log-score split, rescaled sd
  tables_v3/tab_app_split_point.tex  appendix: all horizons, median specifications added
  tables_v3/tab_app_split_dens.tex   appendix: all horizons, rescaled sd
  tables_v3/tab_app_split_nom.tex    appendix: h = 7, 28, nominal sd
"""
from common import *

SPLIT = M + 'results_split/'
LAB = {'AR benchmark': '$\\mathrm{AR}(7)$ benchmark', 'AR + gas': 'AR + gas',
       'best ARX': 'Best ARX', 'best R_MIDAS': 'Best R-MIDAS', 'best R_MIDAS_L7': 'Best R-MIDAS-L7',
       'comb_eq R_MIDAS_L7': 'Comb.\\ R-MIDAS-L7',
       'median ARX': 'Median ARX', 'median R_MIDAS': 'Median R-MIDAS', 'median R_MIDAS_L7': 'Median R-MIDAS-L7'}
SIX = ['AR benchmark', 'AR + gas', 'best ARX', 'best R_MIDAS', 'best R_MIDAS_L7']   # no combinations (Dec 2026)
MED = ['median ARX', 'median R_MIDAS', 'median R_MIDAS_L7']
CTRY = [('de', 'Germany'), ('it', 'Italy')]


def mk(val, p, better):
    """significance marks: stars if the model is better than the benchmark, circles if worse (as marks())"""
    return marks(0.0 if better else 2.0, p, np.nan, np.nan) if np.isfinite(p) else ''


def point_rows(cc, hs, models):
    d = pd.read_csv(SPLIT + 'split_point_%s.csv' % cc)
    d = d.set_index(['h', 'period', 'model', 'scale'])
    out = []
    for h in hs:
        out.append('\\addlinespace[2pt]\\multicolumn{15}{@{}l}{$h=%d$}\\\\' % h)
        for m in models:
            if (h, 'full', m, 'eur') not in d.index:
                continue
            cells = []
            for p in P:
                r = d.loc[(h, p, m, 'eur')]
                if m == 'AR benchmark':
                    cells += ['%.1f' % np.sqrt(r.mse), '%.3f' % r.bias2_share, '%.3f' % r.var_share]
                else:
                    cells += ['%.3f' % r.mse_ratio,
                              '%.3f' % r.bias2_share + mk(r.bias2_share, r.bias2_iut_p, r.d_bias2 < 0),
                              '%.3f' % r.var_share + mk(r.var_share, r.var_diff_p, r.d_var < 0)]
            t = d.loc[(h, 'full', m, 'tr')]
            if m == 'AR benchmark':
                cells += ['%.3f' % t.bias2_share, '%.3f' % t.var_share]
            else:
                cells += ['%.3f' % t.bias2_share + mk(t.bias2_share, t.bias2_iut_p, t.d_bias2 < 0),
                          '%.3f' % t.var_share + mk(t.var_share, t.var_diff_p, t.d_var < 0)]
            out.append('\\quad %s & ' % LAB[m] + ' & '.join(cells) + '\\\\')
    return out


def dens_rows(cc, hs, models, sd):
    d = pd.read_csv(SPLIT + 'split_density_%s.csv' % cc)
    d = d[d.sd == sd].set_index(['h', 'period', 'model'])
    out = []
    for h in hs:
        out.append('\\addlinespace[2pt]\\multicolumn{17}{@{}l}{$h=%d$}\\\\' % h)
        for m in models:
            if (h, 'full', m) not in d.index:
                continue
            cells = []
            for p in P:
                r = d.loc[(h, p, m)]
                cells += ['%+.3f' % r.d_logS + mk(r.d_logS, r.dlogS_p, r.d_logS > 0),
                          '%+.3f' % r.sharpness,          # no marker: no reliable test (see caption)
                          '%+.3f' % r.location + mk(r.location, r.loc_iut_p, r.location > 0),
                          '%+.3f' % r.dispersion + mk(r.dispersion, r.disp_p, r.dispersion > 0)]
            out.append('\\quad %s & ' % LAB[m] + ' & '.join(cells) + '\\\\')
    return out


POINT_HEAD = r'''  \begin{tabular}{@{}l*{14}{c}@{}}
    \toprule
     & \multicolumn{12}{c}{EUR/MWh} & \multicolumn{2}{c}{Transformed} \\
    \cmidrule(lr){2-13}\cmidrule(l){14-15}
     & \multicolumn{3}{c}{Total} & \multicolumn{3}{c}{Pre-crisis} & \multicolumn{3}{c}{Crisis} & \multicolumn{3}{c}{Post-crisis} & \multicolumn{2}{c}{Total} \\
    \cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(lr){11-13}\cmidrule(l){14-15}
     & MSE & bias$^2$ & var. & MSE & bias$^2$ & var. & MSE & bias$^2$ & var. & MSE & bias$^2$ & var. & bias$^2$ & var. \\
    \midrule
'''
DENS_HEAD = r'''  \begin{tabular}{@{}l*{16}{c}@{}}
    \toprule
     & \multicolumn{4}{c}{Total} & \multicolumn{4}{c}{Pre-crisis} & \multicolumn{4}{c}{Crisis} & \multicolumn{4}{c}{Post-crisis} \\
    \cmidrule(lr){2-5}\cmidrule(lr){6-9}\cmidrule(lr){10-13}\cmidrule(l){14-17}
     & $\Delta$logS & sharp. & loc. & disp. & $\Delta$logS & sharp. & loc. & disp. & $\Delta$logS & sharp. & loc. & disp. & $\Delta$logS & sharp. & loc. & disp. \\
    \midrule
'''
POINT_CAP = (r'''Point forecasts: mean squared error split into squared bias and error variance,
    $\mathrm{MSE}=\bar e^{\,2}+T^{-1}\sum_t(e_t-\bar e)^2$ with $e_t=P_t-\hat P_t$. %s
    ``MSE'': ratio to the benchmark MSE (benchmark row: its RMSE in EUR/MWh); ``bias$^2$'' and ``var.'': squared
    bias and error variance as shares of the benchmark MSE, so that the two add up to the MSE ratio (to the
    benchmark's own split in the benchmark row). Last two columns: the same split of the errors on the
    transformed scale (normalised $\operatorname{asinh}$ for Germany, log for Italy), where the median forecast
    is not biased by the skewness of prices. Markers on bias$^2$: intersection--union test of equal squared mean errors, $H_0:\mu_m^2=\mu_0^2$, which
    rejects only if the tests of $\mu_m-\mu_0=0$ and of $\mu_m+\mu_0=0$ both reject \parencite{berger1982multiparameter};
    on var.: test of equal error variances, $\mathrm{E}[(e_{m,t}-\bar e_m)^2-(e_{0,t}-\bar e_0)^2]=0$. All $t$-tests
    use the equal-weighted cosine long-run variance with $\nu=\lfloor0.4\,T^{2/3}\rfloor$ terms and $t_\nu$ critical
    values \parencite{lazarus2018har}. $^{*}$/$^{**}$/$^{***}$: smaller than the benchmark at the 10/5/1\%% level;
    $^{\circ}$: larger. Best
    specifications: lowest total-sample RMSE in each family (Tables~\ref{tab:point-de}--\ref{tab:point-it}),
    which flatters their split; the median specifications of the appendix tables are not selected on the
    evaluation sample. Same evaluation sample as Table~\ref{tab:point-de}, from January 2015.''')
DENS_CAP = (r'''Density forecasts: difference in mean log score from the $\mathrm{AR}(7)$ benchmark,
    $\Delta\mathrm{logS}=\overline{\mathrm{logS}}_m-\overline{\mathrm{logS}}_0$ (positive: model better), split
    exactly into sharpness $-(\overline{\log s}_m-\overline{\log s}_0)$, location
    $-\tfrac12(\bar z_m^{\,2}-\bar z_0^{\,2})$ and dispersion $-\tfrac12(\mathrm{var}\,z_m-\mathrm{var}\,z_0)$,
    where $z_t=u_t/s_t$ is the forecast error on the transformed scale standardised by the predictive standard
    deviation $s_t$ (%s) and the variances have divisor $T$. A positive sharpness term means a narrower
    density, a positive location term a smaller standardised bias, a positive dispersion term a variance of
    the standardised errors closer to zero (not to one: the term rewards errors that are small relative to
    the predicted spread). %s Markers: $\Delta$logS, Diebold--Mariano test as in Table~\ref{tab:crps}; loc., intersection--union test of
    equal squared mean standardised errors; disp., test of equal variances of $z$, both as in
    Table~\ref{tab:split-point}; $^{*}$ for a gain and $^{\circ}$ for a loss. No test is reported for sharp.:
    the rescaled standard deviations are 365-day moving quantities and their differences are too persistent for
    any HAC test to be reliable. Densities from the first date at which the rescaled standard deviation exists for
    both the model and the benchmark, July 2015 at $h=1$ to August 2015 at $h=28$.''')
RECAL = r'rescaled on the last 365 resolved $h$-step errors of the same model, Section~\ref{sec:density}'
NOM = r'nominal, Eq.~\eqref{eq:sigmah}, without rescaling; same days as Table~\ref{tab:split-dens}'
RECAL_NOTE = (r"With the rescaled $s_t$, $s_t^2$ tracks the model's own recent squared errors, so the "
              r'sharpness term partly repeats the point variance of Table~\ref{tab:split-point}; '
              r'Table~\ref{tab:app-split-nom} gives the split with the nominal standard deviation.')


def table(head, rows, cap, label, env='sidewaystable', sep=2.4):
    return ('\\begin{%s}\n  \\centering\n  \\scriptsize\n  \\setlength{\\tabcolsep}{%.1fpt}\n'
            '  \\caption{%s}\n  \\label{%s}\n%s%s\n    \\bottomrule\n  \\end{tabular}\n\\end{%s}\n'
            % (env, sep, cap, label, head, '\n'.join(rows), env))


def by_country(fn, ncol):
    rows = []
    for cc, name in CTRY:
        rows.append('\\addlinespace[3pt]\\multicolumn{%d}{@{}l}{\\textbf{%s}}\\\\' % (ncol, name))
        rows += fn(cc)
    return rows


out = {}
out['tab_split_point'] = table(POINT_HEAD, by_country(lambda cc: point_rows(cc, [7, 28], SIX), 15),
                               POINT_CAP % 'Horizons of one and four weeks.', 'tab:split-point')
out['tab_split_dens'] = table(DENS_HEAD, by_country(lambda cc: dens_rows(cc, [7, 28], SIX, 'recal'), 17),
                              DENS_CAP % (RECAL, RECAL_NOTE + ' Horizons of one and four weeks.'), 'tab:split-dens', sep=1.2)
for cc, name in CTRY:
    out['tab_app_split_point_%s' % cc] = table(
        POINT_HEAD, point_rows(cc, H, SIX + MED),
        POINT_CAP % ('%s, all horizons, with the median specification of each family (median of the 252 '
                     'specifications by total-sample RMSE).' % name), 'tab:app-split-point-%s' % cc)
    out['tab_app_split_dens_%s' % cc] = table(
        DENS_HEAD, dens_rows(cc, H, SIX + MED, 'recal'),
        DENS_CAP % (RECAL, '%s, all horizons, with the median specification of each family.' % name),
        'tab:app-split-dens-%s' % cc, sep=0.9)
out['tab_app_split_nom'] = table(DENS_HEAD, by_country(lambda cc: dens_rows(cc, [7, 28], SIX, 'nominal'), 17),
                                 DENS_CAP % (NOM, 'Horizons of one and four weeks.'), 'tab:app-split-nom', sep=1.2)
for k, v in out.items():
    open(OUTP + 'tables_v3/%s.tex' % k, 'w').write(v)
    print('wrote tables_v3/%s.tex' % k)

# identity checks repeated on the csv (so a stale csv is caught here as well)
for cc, _ in CTRY:
    p = pd.read_csv(SPLIT + 'split_point_%s.csv' % cc); d = pd.read_csv(SPLIT + 'split_density_%s.csv' % cc)
    e1 = (p.bias2 + p['var'] - p.mse).abs().max()
    e2 = (d.sharpness + d.location + d.dispersion - d.d_logS).abs().max()
    e3 = (d.d_logS - d.d_logS_pipeline).abs().max()
    print('%s: |bias2+var-mse| %.1e  |parts-dlogS| %.1e  |dlogS-density_eval| %.1e' % (cc, e1, e2, e3))
    assert e1 < 1e-6 and e2 < 1e-10 and e3 < 1e-10

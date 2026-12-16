import argparse
import numpy as np
import yaml
import ROOT

# database key -> name used for the output objects
SYST_SOURCES = {
    "rawyield": "rawy",
    "bdt_eff": "bdt",
    "np_frac": "prompt_frac",
    "pt_shape": "pt_shape",
}


def get_rel_systs_from_db(db, pt_min, pt_max, cent_mins, cent_maxs):
    """
    Relative (lower, upper) systematics per source and centrality class from the
    systematics database. Values are either a number (symmetric) or [low, high].
    """
    db_pt_bins = list(zip(db['pt_mins'], db['pt_maxs']))
    i_pt = db_pt_bins.index((pt_min, pt_max))

    systs = {}
    for db_name, syst_name in SYST_SOURCES.items():
        lows, highs = [], []
        for cent_min, cent_max in zip(cent_mins, cent_maxs):
            cent_key = f'cent_{cent_min}_{cent_max}'
            value = db['systematics'][cent_key][db_name][i_pt]
            low, high = value if isinstance(value, list) else (value, value)
            lows.append(low)
            highs.append(high)
        systs[syst_name] = (lows, highs)
    return systs


def get_cross_sec_with_syst(config_file_name):
    with open(config_file_name, 'r') as f:
        config = yaml.safe_load(f)
    with open(config['inputs']['cutset'], 'r') as f:
        cutset = yaml.safe_load(f)
    with open(config['sys_unc_db'], 'r', encoding="utf8") as f:
        db = yaml.safe_load(f)

    pt_mins = cutset['pt']['min']
    pt_maxs = cutset['pt']['max']

    cent_mins = cutset['cent']['min']
    cent_maxs = cutset['cent']['max']

    f = ROOT.TFile.Open(config['output_name'], 'recreate')
    f.Close()

    # remove 0-100 bin
    cent_tuples = [(cent_mins[i], cent_maxs[i]) for i in range(len(cent_mins))]
    if (0, 100) in cent_tuples:
        idx = cent_tuples.index((0, 100))
        cent_mins.pop(idx)
        cent_maxs.pop(idx)

    br_db = db['systematics']['br']
    ds_low, ds_high = br_db['ds']['low'], br_db['ds']['high']
    dplus_low, dplus_high = br_db['dplus']['low'], br_db['dplus']['high']

    unc_br_ratio_low_rel = np.sqrt(ds_high**2 + dplus_low**2)
    unc_br_ratio_high_rel = np.sqrt(ds_low**2 + dplus_high**2)

    uncs_low = {}
    uncs_high = {}
    uncs_no_br_low = {}
    uncs_no_br_high = {}
    for pt_min, pt_max in zip(pt_mins, pt_maxs):
        uncs_low[(pt_min, pt_max)] = []
        uncs_high[(pt_min, pt_max)] = []
        uncs_no_br_low[(pt_min, pt_max)] = []
        uncs_no_br_high[(pt_min, pt_max)] = []

        with ROOT.TFile.Open(config['inputs']['ratio_file']) as f:
            g_ratio = f.Get(f'g_ratio_dndeta_{pt_min*10:.0f}_{pt_max*10:.0f}')

        # Get systematics graphs (pt dependent)
        n_cent = g_ratio.GetN()
        if (n_cent != len(cent_mins)):
            raise ValueError(f"Fatal: g_ratio_dndeta_{pt_min*10:.0f}_{pt_max*10:.0f} has {n_cent} points, but the cutset has {len(cent_mins)} centrality classes")
        rel_systs = get_rel_systs_from_db(db, pt_min, pt_max, cent_mins, cent_maxs)

        g_systs_rel_lower = {}
        g_systs_rel_upper = {}
        g_systs_lower = {}
        g_systs_upper = {}
        for syst_name, (lows, highs) in rel_systs.items():
            g_systs_rel_lower[syst_name] = g_ratio.Clone()
            g_systs_rel_upper[syst_name] = g_ratio.Clone()
            g_systs_lower[syst_name] = g_ratio.Clone()
            g_systs_upper[syst_name] = g_ratio.Clone()
            for i_cent in range(n_cent):
                g_systs_rel_lower[syst_name].SetPointY(i_cent, lows[i_cent])
                g_systs_rel_upper[syst_name].SetPointY(i_cent, highs[i_cent])
                g_systs_lower[syst_name].SetPointY(i_cent, lows[i_cent]*g_ratio.GetPointY(i_cent))
                g_systs_upper[syst_name].SetPointY(i_cent, highs[i_cent]*g_ratio.GetPointY(i_cent))

        # Get systematics graphs (cent independent)
        g_systs_rel_lower['br'] = g_ratio.Clone()
        for i_cent in range(g_systs_rel_lower['br'].GetN()):
            g_systs_rel_lower['br'].SetPointY(i_cent, unc_br_ratio_low_rel)

        g_systs_rel_upper['br'] = g_ratio.Clone()
        for i_cent in range(g_systs_rel_upper['br'].GetN()):
            g_systs_rel_upper['br'].SetPointY(i_cent, unc_br_ratio_high_rel)

        with ROOT.TFile.Open(config['output_name'], 'update') as f:
            for syst_name, g_syst in g_systs_rel_lower.items():
                g_syst.Write(f'{syst_name}_lower_{pt_min*10:.0f}_{pt_max*10:.0f}_rel')
            for syst_name, g_syst in g_systs_rel_upper.items():
                g_syst.Write(f'{syst_name}_upper_{pt_min*10:.0f}_{pt_max*10:.0f}_rel')
            for syst_name, g_syst in g_systs_lower.items():
                g_syst.Write(f'{syst_name}_lower_{pt_min*10:.0f}_{pt_max*10:.0f}')
            for syst_name, g_syst in g_systs_upper.items():
                g_syst.Write(f'{syst_name}_upper_{pt_min*10:.0f}_{pt_max*10:.0f}')

        g_total_syst_lower = g_ratio.Clone("g_total_syst_lower")
        g_total_syst_upper = g_ratio.Clone("g_total_syst_upper")
        g_total_syst_rel_lower = g_ratio.Clone("g_total_syst_rel_lower")
        g_total_syst_rel_upper = g_ratio.Clone("g_total_syst_rel_upper")

        g_total_syst_no_br_lower = g_ratio.Clone("g_total_syst_no_br_lower")
        g_total_syst_no_br_upper = g_ratio.Clone("g_total_syst_no_br_upper")
        g_total_syst_no_br_rel_lower = g_ratio.Clone("g_total_syst_no_br_rel_lower")
        g_total_syst_no_br_rel_upper = g_ratio.Clone("g_total_syst_no_br_rel_upper")

        # Evaluate total systematics
        for i in range(g_ratio.GetN()):
            unc_lower = 0
            unc_upper = 0
            for syst_name, g_syst in g_systs_rel_lower.items():
                if syst_name != "br":
                    unc_lower += g_syst.GetPointY(i)**2
            for syst_name, g_syst in g_systs_rel_upper.items():
                if syst_name != "br":
                    unc_upper += g_syst.GetPointY(i)**2

            g_total_syst_no_br_rel_lower.SetPointY(i, np.sqrt(unc_lower))
            g_total_syst_no_br_rel_upper.SetPointY(i, np.sqrt(unc_upper))
            g_total_syst_no_br_lower.SetPointY(i, g_ratio.GetPointY(i)*np.sqrt(unc_lower))
            g_total_syst_no_br_upper.SetPointY(i, g_ratio.GetPointY(i)*np.sqrt(unc_upper))

            uncs_no_br_low[(pt_min, pt_max)].append(g_ratio.GetPointY(i)*np.sqrt(unc_lower))
            uncs_no_br_high[(pt_min, pt_max)].append(g_ratio.GetPointY(i)*np.sqrt(unc_upper))

            unc_lower = np.sqrt(unc_lower + g_systs_rel_lower['br'].GetPointY(i)**2)
            unc_upper = np.sqrt(unc_upper + g_systs_rel_upper['br'].GetPointY(i)**2)

            g_total_syst_rel_lower.SetPointY(i, unc_lower)
            g_total_syst_rel_upper.SetPointY(i, unc_upper)
            g_total_syst_lower.SetPointY(i, g_ratio.GetPointY(i)*unc_lower)
            g_total_syst_upper.SetPointY(i, g_ratio.GetPointY(i)*unc_upper)

            uncs_low[(pt_min, pt_max)].append(g_ratio.GetPointY(i)*unc_lower)
            uncs_high[(pt_min, pt_max)].append(g_ratio.GetPointY(i)*unc_upper)

        g_syst = g_ratio.Clone("g_syst")
        for i in range(g_ratio.GetN()):
            g_syst.SetPointEYlow(i, g_total_syst_lower.GetPointY(i))
            g_syst.SetPointEYhigh(i, g_total_syst_upper.GetPointY(i))

        g_syst_no_br = g_ratio.Clone("g_syst_no_br")
        for i in range(g_ratio.GetN()):
            g_syst_no_br.SetPointEYlow(i, g_total_syst_no_br_lower.GetPointY(i))
            g_syst_no_br.SetPointEYhigh(i, g_total_syst_no_br_upper.GetPointY(i))
        
        with ROOT.TFile.Open(config['output_name'], 'update') as f:
            g_total_syst_upper.Write(f'g_total_syst_upper_{pt_min*10:.0f}_{pt_max*10:.0f}')
            g_total_syst_lower.Write(f'g_total_syst_lower_{pt_min*10:.0f}_{pt_max*10:.0f}')
            g_total_syst_no_br_upper.Write(f'g_total_syst_no_br_upper_{pt_min*10:.0f}_{pt_max*10:.0f}')
            g_total_syst_no_br_lower.Write(f'g_total_syst_no_br_lower_{pt_min*10:.0f}_{pt_max*10:.0f}')
            g_total_syst_rel_upper.Write(f'g_total_syst_upper_{pt_min*10:.0f}_{pt_max*10:.0f}_rel')
            g_total_syst_rel_lower.Write(f'g_total_syst_lower_{pt_min*10:.0f}_{pt_max*10:.0f}_rel')
            g_total_syst_no_br_rel_lower.Write(f'g_total_syst_no_br_lower_{pt_min*10:.0f}_{pt_max*10:.0f}_rel')
            g_total_syst_no_br_rel_upper.Write(f'g_total_syst_no_br_upper_{pt_min*10:.0f}_{pt_max*10:.0f}_rel')
            g_syst.Write(f'g_syst_{pt_min*10:.0f}_{pt_max*10:.0f}')
            g_syst_no_br.Write(f'g_syst_no_br_{pt_min*10:.0f}_{pt_max*10:.0f}')
            g_ratio.Write(f'g_stat_{pt_min*10:.0f}_{pt_max*10:.0f}')

    for i_cent, (cent_min, cent_max) in enumerate(zip(cent_mins, cent_maxs)):
        with ROOT.TFile.Open(config['inputs']['ratio_file']) as f:
            h_stat_vs_pt = f.Get(f'centrality_{cent_min}_{cent_max}/h_ratio')
            g_syst_vs_pt = ROOT.TGraphAsymmErrors(h_stat_vs_pt)
            g_syst_vs_pt_no_br = ROOT.TGraphAsymmErrors(h_stat_vs_pt)
            for i in range(g_syst_vs_pt.GetN()):
                g_syst_vs_pt.SetPointEYlow(i, uncs_low[(pt_mins[i], pt_maxs[i])][i_cent])
                g_syst_vs_pt.SetPointEYhigh(i, uncs_high[(pt_mins[i], pt_maxs[i])][i_cent])
                g_syst_vs_pt_no_br.SetPointEYlow(i, uncs_no_br_low[(pt_mins[i], pt_maxs[i])][i_cent])
                g_syst_vs_pt_no_br.SetPointEYhigh(i, uncs_no_br_high[(pt_mins[i], pt_maxs[i])][i_cent])
        with ROOT.TFile.Open(config['output_name'], 'update') as f:
            h_stat_vs_pt.Write(f'h_stat_vs_pt_{cent_min}_{cent_max}')
            g_syst_vs_pt.Write(f'g_syst_vs_pt_{cent_min}_{cent_max}')
            g_syst_vs_pt_no_br.Write(f'g_syst_vs_pt_no_br_{cent_min}_{cent_max}')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description='Get cross section with systematics')
    parser.add_argument('config_file', help='Configuration file')
    args = parser.parse_args()

    ROOT.TH1.AddDirectory(False)

    get_cross_sec_with_syst(args.config_file)

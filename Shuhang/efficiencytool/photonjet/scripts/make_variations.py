#!/usr/bin/env python3
"""PPG12's systematic variants (efficiencytool/make_bdt_variations.py) as variations of one photonjet p+p config, for the
PPG12 chain: spectrum histograms -> ppg12_yield.sh (CalculatePhotonYield.C) -> plotting/calc_syst_bdt.py --manifest.

Every variant of make_bdt_variations.VARIANTS with a syst_type becomes a config, its overrides applied through
OVERRIDE_MAP, with these adaptations to the reader:
  - ID thresholds: PPG12's values are absolute, for its own lines (config_bdt_nom.yaml). Each moves this config's line
    by PPG12's shift from that nominal. With --tight-lines the variants of that file's syst_type are replaced by its lines.
  - Double-interaction fraction: the double_frac_override of the period feeders <name>_0rad / <name>_1p5mrad becomes
    1 - single_fraction of photonjet.periods 0mrad / 1p5mrad (the reader mixes the periods itself).
  - Period plumbing (run range, lumi, lumi_target, vertex_cut_truth, truth-vertex reweight) is done by photonjet.periods.
    The run range and lumi must equal this config's, all of it is dropped.
  - Aggregate-only variants (iso_generator) get no config: plotting/build_iso_generator_variant.C makes their result
    from the nominal one.
Each variation is classed by the first step it changes: "full" (data and simulation histograms), "sim" (simulation
histograms only, xsec.data_spectra_var_type = the nominal) or "yield" (CalculatePhotonYield only, xsec.spectra_var_type =
the nominal). Every override must be read by the reader (histmakers/PhotonJetConfig.h) or by CalculatePhotonYield.C.
The variations are named <nominal var_type>_<variant>. --nominal gives the set a new nominal var_type and writes its
config (nominal.yaml), for a nominal whose histograms predate the current code. Writes
configs/<system>/syst/<nominal var_type>/<variant>.yaml and manifest.json.

    /usr/bin/python3 scripts/make_variations.py <config.yaml> [--tight-lines lines.json] [--nominal var_type] [--replace OLD=NEW ...]

--replace OLD=NEW: the cross-check NEW of make_bdt_variations.VARIANTS takes the syst_type and syst_role of its variant
OLD, and OLD stays in the set as a cross-check (no syst_type, not aggregated). For the 0.4 % of the 1.48 % energy scale
that is tied to the cluster position resolution and moves with the wider resolution: energyscale148up=energyscale1425up
energyscale148down=energyscale1425down eres_smear_cE0p08=eres_smear_cE0p08_escale0996.

lines.json: {"syst_type": "photon_id_tight", "mode": "max", "variants": [{"name": ..., "role": "max",
"tight": [intercept, slope], "label": ...}, ...]}, "nontight_max" and "nontight_min" optional (the non-tight edges, a
variant without them moves the tight line alone and must stay above the non-tight band). A threshold with an E_T^2 term
(bdt_min_quad, bdt_max_quad) is given as [intercept, slope, quad]. A config with
analysis.rbkg_correction 1 gets R = 1 as its rbkg_correction variation. A config with the purity form bounded at 1
gets another bounded form as its fit-form variation, PPG12's free-amplitude erf can exceed 1: analysis.fit_option 2 (erf
with amplitude 1) gets 3 (exponential approach to 1), 4 (Pade form with its limit at 1) gets 2. --fit-form N names the
form of the variation in place of this rule (an erf nominal with the Pade form with its limit at 1: --fit-form 4).
"""
import argparse
import copy
import json
import os
import sys

from ruamel.yaml import YAML

PJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EFF = os.path.dirname(PJ)
sys.path.insert(0, EFF)
import make_bdt_variations as mbv  # noqa: E402

PLUMBING = {'run_min', 'run_max', 'lumi', 'lumi_target', 'vertex_cut_truth', 'truth_vertex_reweight_on', 'truth_vertex_reweight_file'}
MUST_EQUAL = {'run_min', 'run_max', 'lumi'}
YIELD_KEYS = {'fit_option', 'fittingerror', 'rbkg_correction', 'resultit'}
SIM_KEYS = {'clusterescale', 'cluster_escale_nl_slope', 'cluster_escale_nl_ref_ET', 'cluster_eres_data_p0', 'cluster_eres_data_p1',
            'cluster_eres_data_p2', 'cluster_eres_all_clusters', 'mc_iso_shift', 'reweight', 'double_frac_override'}
LINE_LEAVES = {'bdt_min_intercept', 'bdt_min_slope', 'bdt_max_intercept', 'bdt_max_slope'}
BOUNDED_FIT_VARIATION = {2: 3, 4: 2}   # nominal analysis.fit_option bounded at 1 -> the bounded form of its variation
PERIODS = {'0rad': '0mrad', '1p5mrad': '1p5mrad'}   # PPG12 feeder suffix -> photonjet.periods name
READERS = [open(os.path.join(PJ, 'histmakers', 'PhotonJetConfig.h')).read(), open(os.path.join(EFF, 'CalculatePhotonYield.C')).read()]


def node_at(doc, path):
    for part in path:
        doc = doc[part]
    return doc


def set_value(node, leaf, value, note):
    """node[leaf] = value, its end-of-line comment replaced by `note` (the old one described the nominal)"""
    node[leaf] = value
    token = node.ca.items.get(leaf, [None] * 4)[2] if hasattr(node, 'ca') else None
    if token is not None:
        rest = token.value.split('\n', 1)[1] if '\n' in token.value else ''
        token.value = f'# {note}\n' + rest
    else:
        node.yaml_add_eol_comment(f'# {note}', leaf)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('config')
    p.add_argument('--tight-lines', help='JSON with the lines that replace the variants of one syst_type')
    p.add_argument('--nominal', help='new nominal var_type, its config written as nominal.yaml')
    p.add_argument('--replace', action='append', default=[], metavar='OLD=NEW',
                   help='variant NEW takes the syst_type and syst_role of OLD, OLD stays as a cross-check')
    p.add_argument('--fit-form', type=int, help='analysis.fit_option of the fit-form variation, in place of the rule for a nominal bounded at 1')
    args = p.parse_args()

    yaml = YAML()
    yaml.preserve_quotes = True
    yaml.width = 4096
    with open(args.config) as f:
        base = yaml.load(f)
    with open(os.path.join(EFF, 'config_bdt_nom.yaml')) as f:
        ppg12_nominal = yaml.load(f)
    if args.nominal:
        base['output']['var_type'] = args.nominal
    nominal = base['output']['var_type']
    outdir = os.path.join(PJ, 'configs', base['photonjet']['system'], 'syst', nominal)
    os.makedirs(outdir, exist_ok=True)
    lines = json.load(open(args.tight_lines)) if args.tight_lines else None
    by_name = {v['name']: v for v in mbv.VARIANTS}
    taxonomy = {v['name']: (v.get('syst_type'), v.get('syst_role')) for v in mbv.VARIANTS}
    replaced = dict(pair.split('=') for pair in args.replace)
    for old, new in replaced.items():
        if not taxonomy[old][0] or taxonomy[new][0]:
            sys.exit(f'--replace {old}={new}: {old} must have a syst_type and {new} none')
        taxonomy[new], taxonomy[old] = taxonomy[old], (None, None)
    source = os.path.relpath(os.path.abspath(args.config), PJ)
    manifest = dict(nominal=nominal, source_config=source, nominal_config=None, modes={}, variants=[])
    if lines:
        manifest['modes'][lines['syst_type']] = lines['mode']
    if replaced:
        manifest['replaced'] = replaced

    def write(name, doc, header):
        path = os.path.join(outdir, f'{name}.yaml')
        with open(path, 'w') as f:
            f.write(f'# {header}\n# generated by scripts/make_variations.py from {source}\n')
            yaml.dump(doc, f)
        return os.path.relpath(path, PJ)

    if args.nominal:
        manifest['nominal_config'] = write('nominal', copy.deepcopy(base), f'nominal of the variation set, {source} with var_type {nominal}')
    else:
        manifest['nominal_config'] = source

    def add(name, doc, kind, syst_type, role, changes):
        doc['output']['var_type'] = f'{nominal}_{name}'
        if kind == 'yield':
            doc['xsec']['spectra_var_type'] = nominal
        elif kind == 'sim':
            doc['xsec']['data_spectra_var_type'] = nominal
        tag = f'{syst_type}, {role}' if syst_type else f'cross-check, replaced by {replaced[name]}'
        config = write(name, doc, f'{name} ({tag}, {kind}): ' + '; '.join(changes))
        manifest['variants'].append(dict(name=name, var_type=f'{nominal}_{name}', kind=kind, syst_type=syst_type, syst_role=role,
                                         config=config, changes=changes))
        print(f'{name:28s} {kind:5s} ' + '; '.join(changes))

    for v in mbv.VARIANTS:
        name = v['name']
        syst_type, role = taxonomy[name]
        if name not in replaced and (not syst_type or (lines and syst_type == lines['syst_type'])):
            continue
        if v.get('aggregate_only'):
            manifest['variants'].append(dict(name=name, var_type=f'{nominal}_{name}', kind='derived', syst_type=syst_type,
                                             syst_role=role, config=None, changes=['the nominal result, plotting/build_iso_generator_variant.C']))
            print(f'{name:28s} derived')
            continue
        doc, changes, keys = copy.deepcopy(base), [], set()
        for key, value in v.items():
            if key in mbv._METADATA_KEYS:
                continue
            if key in PLUMBING:
                if key in MUST_EQUAL and float(base['analysis'][key]) != float(value):
                    sys.exit(f'{name}: {key} {value} differs from the config ({base["analysis"][key]})')
                continue
            section, leaf = mbv.OVERRIDE_MAP[key]
            if key == 'rbkg_correction' and base['analysis'].get('rbkg_correction') == value:
                value = 0   # a nominal with R_bkg applied: the variation is R = 1
            if key == 'fit_option':   # a nominal bounded at 1: the variation is another bounded form
                value = BOUNDED_FIT_VARIATION.get(base['analysis'].get('fit_option'), value)
                if args.fit_form is not None:
                    value = args.fit_form
                if value == base['analysis'].get('fit_option'):
                    sys.exit(f'{name}: the fit-form variation has the fit_option of the nominal ({value})')
            if not any(f'"{leaf}"' in text for text in READERS):
                sys.exit(f'{name}: {leaf} is read neither by the reader nor by CalculatePhotonYield.C')
            node = node_at(doc, section)
            where = '.'.join(section + [leaf])
            if leaf in LINE_LEAVES and section[-1] in ('tight', 'non_tight'):
                shift = float(value) - float(node_at(ppg12_nominal, section)[leaf])
                # PPG12's own value where this config has PPG12's line, else the shifted line without float noise
                new = value if float(node[leaf]) == float(node_at(ppg12_nominal, section)[leaf]) else round(float(node[leaf]) + shift, 10)
                changes.append(f'{where} {node[leaf]} -> {new} (PPG12 shift {shift:+.6g})')
                set_value(node, leaf, new, f'{name}: nominal {node[leaf]} {shift:+.6g} (PPG12 {node_at(ppg12_nominal, section)[leaf]} -> {value})')
            else:
                changes.append(f'{where} {node.get(leaf)} -> {value}')
                set_value(node, leaf, value, f'{name}: nominal {node.get(leaf)}')
            keys.add(key)
        for suffix, period in PERIODS.items():
            feeder = by_name.get(f'{name}_{suffix}', {})
            if 'double_frac_override' in feeder:
                entry = next(x for x in doc['photonjet']['periods'] if x['name'] == period)
                new = round(1 - float(feeder['double_frac_override']), 6)
                changes.append(f'photonjet.periods {period} single_fraction {entry["single_fraction"]} -> {new}')
                set_value(entry, 'single_fraction', new, f'{name}: 1 - double fraction {feeder["double_frac_override"]}, nominal {entry["single_fraction"]}')
                keys.add('double_frac_override')
        if not keys:
            sys.exit(f'{name}: changes nothing in this config')
        kind = 'yield' if keys <= YIELD_KEYS else ('sim' if keys <= YIELD_KEYS | SIM_KEYS else 'full')
        add(name, doc, kind, syst_type, role, changes)

    def threshold(coefficients, et):
        return sum(float(c) * et ** power for power, c in enumerate(coefficients))

    for t in (lines or {}).get('variants', []):
        doc, changes = copy.deepcopy(base), []
        blocks = [('tight', 'bdt_min', t['tight'])]
        if 'nontight_max' in t:
            blocks.append(('non_tight', 'bdt_max', t['nontight_max']))
        else:
            edge = doc['analysis']['non_tight']
            upper = [edge['bdt_max_intercept'], edge['bdt_max_slope'], edge.get('bdt_max_quad', 0)]
            for et in base['analysis']['pT_bins']:
                if threshold(t['tight'], et) < threshold(upper, et):
                    sys.exit(f'{t["name"]}: the tight line is below the non-tight upper edge at {et} GeV')
        if 'nontight_min' in t:
            blocks.append(('non_tight', 'bdt_min', t['nontight_min']))
        for block, stem, values in blocks:
            node = doc['analysis'][block]
            if len(values) == 2 and float(node.get(f'{stem}_quad', 0)) != 0:
                sys.exit(f'{t["name"]}: analysis.{block}.{stem} has an E_T^2 term here, give [intercept, slope, quad]')
            for leaf, value in zip((f'{stem}_intercept', f'{stem}_slope', f'{stem}_quad'), values):
                changes.append(f'analysis.{block}.{leaf} {node.get(leaf, 0)} -> {value}')
                set_value(node, leaf, value, f'{t["name"]}: {t["label"]}, nominal {node.get(leaf, 0)}')
        add(t['name'], doc, 'full', lines['syst_type'], t['role'], changes)

    with open(os.path.join(outdir, 'manifest.json'), 'w') as f:
        json.dump(manifest, f, indent=1)
    kinds = [v['kind'] for v in manifest['variants']]
    print(f'{len(kinds)} variations ({", ".join(f"{kinds.count(k)} {k}" for k in ("full", "sim", "yield", "derived"))}) in {outdir}')


if __name__ == '__main__':
    main()

# /// script
# requires-python = ">=3.10"
# dependencies = ["marimo>=0.9", "numpy>=1.26", "rdkit>=2024.3; sys_platform != 'emscripten'"]
# ///
"""TS Second Opinion app. Run inside the repository (marimo run apps/demo.py), or on its own anywhere, e.g. molab:
it then downloads the code and data from github.com/tammy357/ts-second-opinion on first start (about 20 MB).
It also runs entirely in a web browser (WebAssembly): https://tammy357.github.io/ts-second-opinion/app/"""
import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="TS Second Opinion")


@app.cell
async def _():
    import json, shutil, sys
    from pathlib import Path
    import numpy as np
    import marimo as mo

    import os
    IN_BROWSER = sys.platform == 'emscripten' or bool(os.environ.get('TSSO_SIMULATE_BROWSER'))   # the env var is for tests

    async def _browser_root():
        """In the browser (Pyodide), fetch the code and data bundle published with the GitHub Pages site."""
        import io, zipfile
        from pyodide.http import pyfetch
        dest = Path('/tmp/ts-second-opinion')
        if (dest / 'tsso' / 'checks').is_dir():
            return dest
        urls = []
        try:
            _loc = str(mo.notebook_location())
            if _loc.startswith('http'):
                urls.append(_loc.rstrip('/') + '/bundle.zip')
        except Exception:
            pass
        urls += ['https://tammy357.github.io/ts-second-opinion/app/bundle.zip',
                 'https://raw.githubusercontent.com/tammy357/ts-second-opinion/main/docs/app/bundle.zip']
        with mo.status.spinner(title='Loading the rules and the example data (about 2 MB)...'):
            for _u in urls:
                try:
                    _r = await pyfetch(_u)
                    if _r.ok:
                        zipfile.ZipFile(io.BytesIO(await _r.bytes())).extractall(dest)
                        return dest
                except Exception:
                    continue
        raise RuntimeError('Could not download the app bundle from ' + ', '.join(urls))

    def _find_root():
        try:
            here = Path(__file__).resolve().parent.parent
        except NameError:
            here = Path.cwd()
        if (here / 'tsso' / 'checks').is_dir() and (here / 'data').is_dir():
            return here
        import tarfile, tempfile, urllib.request
        cache = Path(tempfile.gettempdir()) / 'ts-second-opinion-main'
        if not (cache / 'tsso' / 'checks').is_dir():
            url = 'https://codeload.github.com/tammy357/ts-second-opinion/tar.gz/refs/heads/main'
            with mo.status.spinner(title='First start: downloading the code and data from GitHub (about 20 MB)...'):
                tmp = Path(tempfile.mkdtemp())
                archive = tmp / 'repo.tar.gz'
                urllib.request.urlretrieve(url, archive)
                with tarfile.open(archive) as tf:
                    try:
                        tf.extractall(tmp, filter='data')
                    except TypeError:          # Python without extraction filters
                        tf.extractall(tmp)
                top = next(p for p in tmp.iterdir() if p.is_dir())
                if cache.exists():
                    shutil.rmtree(cache)
                shutil.move(str(top), str(cache))
        return cache

    ROOT = (await _browser_root()) if IN_BROWSER else _find_root()
    sys.path.insert(0, str(ROOT))
    from tsso.data import load_reactions
    from tsso.triage import load_checks, triage, ORCA_TEMPLATE
    from tsso.stereo import stereocentre_status
    from tsso.viewer import compare_html
    from tsso.report import report_html
    from tsso.service import build_reaction, infer_smiles
    from tsso.chem import charge_and_multiplicity, BACKEND as CHEM_BACKEND
    from tsso.feedback import feedback_url
    from tsso.geometry import dmae
    from tsso.metrics import handedness_correct
    from tsso.sandbox import run_check
    from tsso.llm import available_backends
    return (CHEM_BACKEND, IN_BROWSER, ORCA_TEMPLATE, ROOT, available_backends, build_reaction, charge_and_multiplicity,
            compare_html, dmae, feedback_url, handedness_correct, infer_smiles, json, load_checks, load_reactions, mo, np,
            report_html, run_check, shutil, stereocentre_status, triage)


@app.cell
def _(ROOT, json, load_checks, load_reactions):
    _slim = ROOT / 'data' / 'app_examples.json.gz'       # the browser bundle carries only the worked examples
    by_id = {r.id: r for r in (load_reactions(_slim) if _slim.exists() else load_reactions())}
    checks = load_checks()
    metrics = json.load(open(ROOT / 'results' / 'metrics.json'))
    tri = json.load(open(ROOT / 'results' / 'triage_summary.json'))
    cert = json.load(open(ROOT / 'results' / 'certify.json'))
    explanations = json.load(open(ROOT / 'results' / 'explanations.json'))['examples']
    authoring = [json.loads(l) for f in ('authoring_log_run1.jsonl', 'authoring_log.jsonl')
                 for l in open(ROOT / 'results' / f)]
    EXAMPLES = {
        3509: {'title': 'Every model got the handedness wrong',
               'note': 'All 8 GoFlow guesses put C2 the wrong way round. Their interatomic distances are almost '
                       'perfect, so D-MAE and chirality-blind RMSD call them accurate, but each one is the TS of the '
                       'mirror-image reaction.'},
        5877: {'title': 'Only part of the molecule is flipped',
               'note': 'One of three stereocentres is inverted: the guess is the TS of a diastereomer, whose energy '
                       'really differs. Mirroring would invert the two correct centres, so it cannot be repaired.'},
        1292: {'title': 'The models disagree',
               'note': 'Two guesses pass every rule, but the models disagree a lot about the geometry. This is '
                       'where a DFT check pays off.'},
        2577: {'title': 'A guess you can trust',
               'note': 'Every guess passes every rule, both stereocentres are right and the models agree closely.'},
        1093: {'title': 'A problem in the dataset',
               'note': 'Every guess breaks the reacting-bond rule. Looking closer, the atom-mapped SMILES says the '
                       'N5–O6 bond breaks, but the reactant, TS and product geometries all keep it near 1.4 Å, so this '
                       'RDB7 entry looks inconsistent rather than the model being wrong.'},
    }
    return EXAMPLES, authoring, by_id, cert, checks, explanations, metrics, tri


@app.cell
def _(cert, metrics, mo):
    _fa = metrics['final_answer']
    _c5 = next(d for d in cert['geometry']['conformal'] if d['target'] == 0.05)

    def _tile(value, label):
        return (f"<div style='flex:1;min-width:200px;padding:14px 16px;border:1px solid #e3e2de;border-radius:12px;background:#fff'>"
                f"<div style='font-size:28px;font-weight:750;line-height:1.1'>{value}</div>"
                f"<div style='color:#55534e;font-size:13px;margin-top:6px'>{label}</div></div>")

    mo.Html(
        "<div style='padding:4px 0 6px'>"
        "<div style='font-size:13px;letter-spacing:.05em;text-transform:uppercase;color:#55534e'>Open Scientific Intelligence Hackathon 2026 · Visionary Award</div>"
        "<h1 style='margin:6px 0 8px;font-size:34px'>TS Second Opinion</h1>"
        "<p style='font-size:17px;margin:0 0 14px;max-width:760px'><b>Check, repair and triage machine-learned transition-state "
        "guesses before you spend DFT.</b> Try an example or upload your own reaction: you get a verdict, the reasons, "
        "a repaired guess you can see in 3D, and a ready ORCA input.</p>"
        "<div style='display:flex;gap:12px;flex-wrap:wrap'>"
        + _tile(f"{100 * metrics['stereo_checks_recall_of_stereo_errors']:.0f}%",
                "of wrong-handed GoFlow guesses caught by two LLM-written rules. Most pass D-MAE, RMSD and even a DFT frequency check.")
        + _tile(f"{100 * _fa['single_model_avg']['stereo_bad_rate']:.0f}% → {100 * _fa['check_aware_plus_mirror']['stereo_bad_rate']:.0f}%",
                "final answers with the wrong handedness, before → after checking and mirror repair, with no DFT")
        + _tile(f"{100 * _c5['mean_share_trusted']:.0f}%",
                f"of reactions trusted at a 5% target geometry-error rate, on average (actual {100 * _c5['mean_error_among_trusted']:.1f}%), "
                "if new reactions resemble the calibration set")
        + "</div></div>")
    return


@app.cell
def _(CHEM_BACKEND, EXAMPLES, ROOT, mo):
    example = mo.ui.radio(options={v['title']: str(k) for k, v in EXAMPLES.items()},
                          value=next(iter(EXAMPLES.values()))['title'])
    _can_infer = CHEM_BACKEND == 'rdkit'
    smiles_in = mo.ui.text_area(placeholder='[C:1]([H:4])([H:5])[H:6]...>>...', full_width=True,
                                label=('Atom-mapped reaction SMILES (optional: leave it empty to read bonds and stereocentres '
                                       'from the geometries; every file must then list the same atoms in the same order)'
                                       if _can_infer else
                                       'Atom-mapped reaction SMILES (every atom mapped, hydrogens too). In the browser it is '
                                       'needed; installed on your computer, three .xyz files are enough'))
    charge_in = mo.ui.number(value=0, start=-6, stop=6, step=1, label='Charge (used without a SMILES)')
    mult_in = mo.ui.number(value=1, start=1, stop=7, step=1, label='Multiplicity (used without a SMILES)')
    reactant_in = mo.ui.file(filetypes=['.xyz'], label='Reactant .xyz')
    product_in = mo.ui.file(filetypes=['.xyz'], label='Product .xyz')
    guesses_in = mo.ui.file(filetypes=['.xyz'], multiple=True, label='TS guess(es) .xyz')
    order_in = mo.ui.dropdown({'by atom-map number': 'map', 'in the order of the SMILES': 'smiles'},
                              value='by atom-map number', label='Atoms in my files are listed')
    check_btn = mo.ui.run_button(label='Check my TS guesses', kind='success')
    _d = ROOT / 'examples' / 'rdb7_3509'
    _files = mo.hstack([mo.download(data=(_d / f).read_bytes(), filename=f, label=f)
                        for f in ('reaction.smi', 'reactant.xyz', 'product.xyz', 'guesses.xyz')], justify='start')
    mode = mo.ui.tabs({
        'Try an example': mo.vstack([
            mo.md('Each case is a real GoFlow prediction (8 models) for a reaction in the RDB7 test set.'), example]),
        'Check your own reaction': mo.vstack([
            mo.md('Works with any TS generator and any elements. Give one or more guesses: several (models, seeds or '
                  'samples) add the model-disagreement signal. With a SMILES, charge and multiplicity are read from it.'),
            smiles_in, mo.hstack([reactant_in, product_in, guesses_in], justify='start'),
            mo.hstack([order_in] + ([charge_in, mult_in] if _can_infer else []), justify='start'), check_btn,
            mo.accordion({'No files to hand? Download a ready example and upload it here': _files})]),
    })
    mo.vstack([mo.md('## 1 · Check a TS guess'), mode])
    return charge_in, check_btn, example, guesses_in, mode, mult_in, order_in, product_in, reactant_in, smiles_in


@app.cell
def _(CHEM_BACKEND, build_reaction, by_id, charge_and_multiplicity, charge_in, check_btn, checks, example, guesses_in,
      infer_smiles, mo, mode, mult_in, order_in, product_in, reactant_in, smiles_in, tri, triage):
    own = mode.value == 'Check your own reaction'
    inferred = None
    if own:
        mo.stop(not check_btn.value, mo.callout(mo.md('Add the `.xyz` files (and the SMILES, if you have one), then press '
                                                      '**Check my TS guesses**.'), kind='neutral'))
        _rxn, _err = None, None
        if not (reactant_in.value and product_in.value and guesses_in.value):
            _err = 'Please add the reactant, the product and at least one TS guess.'
        else:
            _txt = lambda _b: _b.decode('utf-8-sig', errors='replace')      # any encoding, with or without a BOM
            _r, _p = _txt(reactant_in.contents()), _txt(product_in.contents())
            _g = [_txt(f.contents) for f in guesses_in.value]
            _smi, _order = smiles_in.value.strip(), order_in.value
            if not _smi and CHEM_BACKEND != 'rdkit':
                _err = ('In the browser, please add the atom-mapped SMILES. Installed on your computer '
                        '(pip install git+https://github.com/tammy357/ts-second-opinion), three .xyz files are enough.')
            elif not _smi:
                inferred = infer_smiles(_r, _p, _g, int(charge_in.value), int(mult_in.value))
                if 'error' in inferred:
                    _err = inferred['error']
                else:
                    _smi, _order = inferred['smiles'], 'map'
            if _err is None:
                _rxn, _err = build_reaction(_smi, _r, _p, _g, _order)
        if _err is not None:
            import html as _html
            _msg = _html.escape(_err[0].upper() + _err[1:])
            mo.stop(True, mo.callout(mo.Html(f'<b>Could not check this reaction.</b> {_msg}'), kind='danger'))
        rxn, ex, title = _rxn, None, 'Your reaction'
        charge, mult = (int(charge_in.value), int(mult_in.value)) if inferred else charge_and_multiplicity(rxn.smiles)
    else:
        ex = int(example.value)
        rxn, title, charge, mult = by_id[ex], f'RDB7 reaction {ex}', 0, 1
    t = triage(rxn, checks, tri['amber_cutoff_A'])
    return charge, ex, inferred, mult, rxn, t, title


@app.cell
def _(EXAMPLES, charge, ex, feedback_url, inferred, mo, mult, np, rxn, t, title):
    _col = {'green': ('#137333', '#e6f4ea', '✓', 'Trust', 'Passes every rule and the models agree.'),
            'amber': ('#9a5b00', '#fdf1dc', '!', 'Check with DFT', 'Passes the rules, but the models disagree a lot.'),
            'red': ('#b3261e', '#fbe9e7', '✕', 'Re-generate', 'Still breaks a rule after repair.')}[t.verdict]
    _n = len(rxn.preds)
    _facts = [f'{_n - len(t.rejected_models)} of {_n} raw guesses pass every rule',
              'mirror-image repair applied' if t.mirrored else ('no repair needed' if t.verdict != 'red' else 'cannot be repaired'),
              'one guess: no disagreement signal' if np.isnan(t.disagreement) else f'model disagreement {t.disagreement:.3f} Å',
              f'charge {charge}, multiplicity {mult}']
    _note = (f"<p style='margin:10px 0 0;color:#33322e'>{EXAMPLES[ex]['note']}</p>" if ex else '')
    from tsso.audit import audit_reaction as _audit_reaction, describe as _describe
    _warn = _describe(_audit_reaction(rxn))
    _card = mo.Html(
        f"<div style='border:2px solid {_col[0]};border-radius:14px;padding:16px 18px;background:#fff;margin-top:6px'>"
        f"<div style='display:flex;gap:16px;align-items:center'>"
        f"<div style='flex:none;width:64px;height:64px;border-radius:14px;background:{_col[1]};color:{_col[0]};"
        f"display:grid;place-items:center;font-size:32px;font-weight:800'>{_col[2]}</div>"
        f"<div><div style='color:#55534e;font-size:13px'>{title}</div>"
        f"<div style='font-size:26px;font-weight:750;color:{_col[0]}'>{_col[3]}</div>"
        f"<div style='color:#55534e'>{_col[4]}</div></div></div>"
        f"<div style='display:flex;flex-wrap:wrap;gap:8px;margin-top:12px'>"
        + ''.join(f"<span style='background:#f1f0ec;border-radius:999px;padding:3px 10px;font-size:13px;color:#55534e'>{f}</span>" for f in _facts)
        + f"</div>{_note}</div>")
    _box = mo.callout(mo.md('**Data check: the structures disagree with the SMILES.** ' + ' '.join(_warn)
                            + ' The verdict above takes the SMILES at its word.'), kind='warn') if _warn else None
    from html import escape as _escape_attr
    _inf = mo.callout(mo.md('**SMILES read from the geometries.** Check the bonds it implies; to override it, paste your '
                            f'own.\n\n`{rxn.smiles}`' + ''.join(f'\n\n{_n}' for _n in inferred['notes'][1:])),
                      kind='info') if inferred else None
    _url = feedback_url(t.verdict, [_n for _n, _ in t.failed_rules], t.mirrored, len(rxn.preds),
                        None if ex else ('read from the reactant and product geometries' if inferred else 'given'))
    _fb = mo.Html(f"<p style='margin:8px 0 0;font-size:14px'><a href='{_escape_attr(_url, quote=True)}' target='_blank'>"
                  "Was this verdict right? Tell us</a> <span style='color:#55534e'>(opens a GitHub issue form; it shares "
                  "the verdict, never your structures)</span></p>")
    mo.vstack([_x for _x in (_card, _inf, _box, _fb) if _x is not None])
    return


@app.cell
def _(mo):
    reveal = mo.ui.switch(label='Overlay the reference DFT TS (examples only; never used for the verdict)', value=False)
    return (reveal,)


@app.cell
def _(compare_html, ex, mo, reveal, rxn, stereocentre_status, t):
    _raw = rxn.preds[t.chosen_model]
    _html = compare_html(rxn, _raw, t.xyz, stereocentre_status(rxn, _raw), stereocentre_status(rxn, t.xyz),
                         labels=(f'Best raw guess (guess {t.chosen_model + 1})',
                                 'Recommended (mirror-repaired)' if t.mirrored else 'Recommended'),
                         reference=rxn.ts_ref_xyz if (ex and reveal.value) else None)
    mo.vstack([mo.md('### Why'), mo.md('\n'.join(f'- {r}' for r in t.reasons)),
               mo.md('### Raw guess and recommended guess'), mo.iframe(_html, height='400px'),
               reveal if ex else mo.md('')])
    return


@app.cell
def _(checks, mo, run_check, rxn, stereocentre_status, t):
    _mark = {True: "<span style='color:#137333;font-weight:600'>✓ right</span>",
             False: "<span style='color:#b3261e;font-weight:600'>✕ inverted</span>",
             None: "<span style='color:#55534e'>too flat to judge</span>"}
    _st_raw, _st_rec = stereocentre_status(rxn, rxn.preds[t.chosen_model]), stereocentre_status(rxn, t.xyz)
    _srows = ''.join(f"<tr><td>{a['label']}</td><td>{a['compared_with']}</td><td>{_mark[a['ok']]}</td><td>{_mark[b['ok']]}</td></tr>"
                     for a, b in zip(_st_raw, _st_rec)) or "<tr><td colspan=4 style='color:#55534e'>No stereocentres in this reaction.</td></tr>"
    _rrows = ''
    for _name, _fn in checks.items():
        _ok, _detail = run_check(_fn, rxn, t.xyz)
        _res = {True: "<span style='color:#137333;font-weight:600'>✓ passes</span>",
                False: "<span style='color:#b3261e;font-weight:600'>✕ fails</span>",
                None: "<span style='color:#55534e'>could not run</span>"}[_ok]
        if _ok and str(_detail).startswith('rule not applicable'):
            _res, _detail = "<span style='color:#55534e'>– n/a</span>", 'nothing in this reaction for this rule to check'
        _rrows += f"<tr><td><code>{_name}</code></td><td>{_res}</td><td>{_detail}</td></tr>"
    _tab = "style='width:100%;border-collapse:collapse;font-size:14px'"
    _th = lambda *c: '<tr>' + ''.join(f"<th style='text-align:left;color:#55534e;font-weight:600;padding:6px 8px;border-bottom:1px solid #e3e2de'>{x}</th>" for x in c) + '</tr>'
    mo.accordion({
        'Stereocentres, raw vs recommended': mo.Html(f"<table {_tab}>{_th('Atom', 'Compared with', 'Raw guess', 'Recommended')}{_srows}</table>"),
        'Every rule on the recommended guess': mo.Html(f"<table {_tab}>{_th('Rule', 'Result', 'Detail')}{_rrows}</table>"),
    })
    return


@app.cell
def _(mo, rxn, stereocentre_status, t):
    _wrong = [_s['label'] for _s in stereocentre_status(rxn, t.xyz) if _s['ok'] is False]
    flip_btn = mo.ui.run_button(label=f"Invert only {', '.join(_wrong) or 'the wrong centres'} (experimental)",
                                disabled=not _wrong)
    _ui = mo.vstack([
        mo.md('### Partly flipped? Invert only the wrong centre (experimental)'),
        mo.md(f"The recommended guess still has {', '.join(_wrong)} the wrong way round, and mirroring would break the "
              'correct centres. This reflects just that centre and its smallest branch (usually one hydrogen) through '
              'the plane of its other neighbours: the centre is inverted and every bond to it keeps its length. The '
              'rules then check the result.'),
        flip_btn]) if _wrong else mo.md('')
    _ui
    return (flip_btn,)


@app.cell
def _(checks, compare_html, flip_btn, mo, run_check, rxn, stereocentre_status, t):
    mo.stop(not flip_btn.value)
    from tsso.stereo_edit import edit_stereo as _edit_stereo
    _y, _edited = _edit_stereo(rxn, t.xyz)
    if _y is None:
        mo.stop(True, mo.callout(mo.md('Every branch at this centre is part of a ring, so it cannot be inverted locally.'),
                                 kind='warn'))
    _failed = [(_n, _d) for _n, _fn in checks.items() for _ok, _d in [run_check(_fn, rxn, _y)] if _ok is False]
    _names = ', '.join(_edited)
    _msg = (f"**{_names} inverted: the edited guess passes every rule.** Still check it with DFT: in our tests on 9,552 "
            'single GoFlow guesses, this fixed the handedness in 40 of 49 cases and never broke it, but 41 of those 49 '
            'had other geometry errors too.' if not _failed else
            f"**{_names} inverted, and {_names} now has the right handedness, but the edited guess breaks "
            + ', '.join(f'"{_n}" ({_d})' for _n, _d in _failed)
            + '.** Partly flipped guesses are usually wrong in other ways too (41 of 49 in our tests), so re-generate it.')
    _html = compare_html(rxn, t.xyz, _y, stereocentre_status(rxn, t.xyz), stereocentre_status(rxn, _y),
                         labels=('Recommended guess', f'{_names} inverted'))
    mo.vstack([mo.callout(mo.md(_msg), kind='success' if not _failed else 'warn'), mo.iframe(_html, height='400px')])
    return


@app.cell
def _(ORCA_TEMPLATE, charge, checks, dmae, ex, handedness_correct, mo, mult, report_html, rxn, t, title):
    _score = ({'dmae_A': dmae(t.xyz, rxn.ts_ref_xyz), 'stereo_correct': handedness_correct(rxn, t.xyz, rxn.ts_ref_xyz)}
              if ex else None)
    _stem = f'rxn{ex}_ts' if ex else 'my_reaction_ts'
    _xyz = '\n'.join([str(rxn.n), f'TS Second Opinion recommended guess ({title})'] +
                     [f'{s} {a:.6f} {b:.6f} {c:.6f}' for s, (a, b, c) in zip(rxn.symbols, t.xyz)]) + '\n'
    _src = f"guess {t.chosen_model + 1}{' (mirror image)' if t.mirrored else ''}; verdict {t.verdict}"
    mo.vstack([mo.md('### Take it with you'), mo.hstack([
        mo.download(data=report_html(rxn, t, checks, charge, mult, title, _score).encode(),
                    filename=f'{_stem}_report.html', label='Report card (.html)'),
        mo.download(data=_xyz.encode(), filename=f'{_stem}.xyz', label='Recommended TS (.xyz)'),
        mo.download(data=ORCA_TEMPLATE.format(rid=title, source=_src, xyzname=f'{_stem}.xyz', charge=charge,
                                              mult=mult).encode(), filename=f'{_stem}.inp',
                    label='ORCA OptTS + Freq input'),
    ], justify='start')])
    return


@app.cell
def _(IN_BROWSER, mo, shutil):
    api_key = mo.ui.text(kind='password', placeholder='sk-ant-...', label='Your Anthropic API key')
    explain_btn = mo.ui.run_button(label='Ask Claude to explain this verdict',
                                   disabled=not IN_BROWSER and shutil.which('claude') is None,
                                   tooltip='Needs the Claude Code CLI, or (in the browser) your own Anthropic API key')
    return api_key, explain_btn


@app.cell
async def _(IN_BROWSER, api_key, ex, explain_btn, explanations, mo, rxn, t):
    _key_note = mo.md("<span style='color:#55534e;font-size:12px'>Uses your own Anthropic API key (one short Claude call). "
                      "It stays in this browser tab and is sent only to api.anthropic.com.</span>")
    _prompt = ('You are helping a computational chemist decide whether to trust a machine-learned transition-state guess. '
               'In 3 short sentences, plain English, no headings, explain the verdict and what to do next. Use only '
               'these facts and do not suggest a repair they do not support.\n'
               f'Reaction (atom-mapped SMILES): {rxn.smiles}\nVerdict: {t.verdict}\n' + '\n'.join(t.reasons))
    if ex and str(ex) in explanations:
        _out = mo.callout(mo.md("**Claude's explanation** (generated in advance with the Claude Code CLI, "
                                "from the facts above):\n\n" + explanations[str(ex)]['explanation']), kind='info')
    elif explain_btn.value and IN_BROWSER:
        if not api_key.value.strip():
            _out = mo.vstack([mo.hstack([api_key, explain_btn], justify='start'),
                              mo.callout(mo.md('Paste your Anthropic API key first (console.anthropic.com → API keys).'), kind='warn')])
        else:
            from pyodide.http import pyfetch as _fetch_x
            from tsso.llm import ask_text_async
            try:
                with mo.status.spinner(title='Asking Claude...'):
                    _text, _model = await ask_text_async(_prompt, api_key.value.strip(), _fetch_x,
                                                         system='You are a careful computational chemist. Answer in under 90 words.')
                _out = mo.callout(mo.md(f"**Claude's explanation** ({_model}, from the facts above):\n\n{_text.strip()}"), kind='info')
            except Exception as _e:
                import html as _hx
                _out = mo.callout(mo.Html(f'<b>Could not ask Claude.</b> {_hx.escape(str(_e))}'), kind='danger')
    elif explain_btn.value:
        import subprocess as _sp
        with mo.status.spinner(title='Asking Claude...'):
            _res = _sp.run(['claude', '-p'], input=_prompt, capture_output=True, text=True, timeout=180)
        _out = mo.callout(mo.md(_res.stdout.strip() or _res.stderr.strip()), kind='info')
    elif IN_BROWSER:
        _out = mo.vstack([mo.hstack([api_key, explain_btn], justify='start'), _key_note])
    else:
        _out = explain_btn
    _out
    return


@app.cell
def _(ROOT, mo):
    import re as _re
    _rows = []
    for _p in sorted((ROOT / 'tsso' / 'checks').glob('*.py')):
        _src = _p.read_text()
        _rule = _re.search(r'^RULE = "(.*)"$', _src, _re.M)
        _gate = _re.search(r'passes ([\d.]+)%; rejects (\d+)% of mirror images and (\d+)% of noisy', _src)
        _rows.append({'rule': _rule.group(1) if _rule else _p.stem, 'real TSs accepted': f'{_gate.group(1)}%' if _gate else '',
                      'mirror images caught': f'{_gate.group(2)}%' if _gate else '', 'noisy TSs caught': f'{_gate.group(3)}%' if _gate else ''})
    mo.vstack([
        mo.md('## 2 · Rule Studio: plain English in, tested code out'),
        mo.md('A chemist writes a rule as a sentence. Claude writes the Python, and the **gate** keeps it only if it '
              'accepts at least 99% of 9,540 real DFT transition states, never crashes, and catches at least 1% of '
              'mirrored or distorted ones. Otherwise Claude gets the failures back and rewrites it. The six rules in use:'),
        mo.ui.table(_rows, selection=None, page_size=10)])
    return


@app.cell
def _(authoring, mo):
    _runs = {f"{e['name']}: {len(e['attempts'])} attempts": i for i, e in enumerate(authoring) if len(e['attempts']) > 1}
    replay = mo.ui.dropdown(_runs, value='h_transfer: 2 attempts' if 'h_transfer: 2 attempts' in _runs else next(iter(_runs)),
                            label='Replay a recorded run where the first attempt failed')
    replay
    return (replay,)


@app.cell
def _(authoring, mo, replay):
    _e = authoring[replay.value]
    _cards = []
    for _a in _e['attempts']:
        if _a['accepted']:
            _verdict, _col = 'Accepted: kept', '#137333'
        elif _a['crash_rate'] > 0:
            _verdict, _col = f"Rejected: crashed on {100 * _a['crash_rate']:.2f}% of structures", '#b3261e'
        elif _a['pass_rate'] < 0.99:
            _verdict, _col = f"Rejected: too strict, it called {100 * (1 - _a['pass_rate']):.1f}% of real TSs wrong", '#b3261e'
        else:
            _verdict, _col = 'Rejected: it almost never fires, so it would add nothing', '#b3261e'
        _cards.append(mo.vstack([
            mo.Html(f"<div style='border-left:4px solid {_col};padding:6px 12px'><b>Attempt {_a['attempt']}</b> · accepts "
                    f"{100 * _a['pass_rate']:.1f}% of real TSs (needs ≥ 99%) · catches {100 * _a['rejects_mirror_images']:.1f}% "
                    f"of mirror images and {100 * _a['rejects_noisy_geometries']:.1f}% of distorted TSs<br>"
                    f"<span style='color:{_col};font-weight:600'>{_verdict}</span></div>"),
            mo.accordion({'Code Claude wrote': mo.md(f"```python\n{_a['code']}\n```")})]))
    mo.vstack([mo.md(f"**Rule:** “{_e['rule']}”")] + _cards)
    return


@app.cell
def _(IN_BROWSER, api_key, available_backends, mo):
    new_rule = mo.ui.text_area(placeholder='e.g. Hydrogens that move between atoms sit roughly between them at the transition state.',
                               label='Try your own rule', full_width=True)
    write_btn = mo.ui.run_button(label='Write and test it with Claude')
    _b = available_backends()
    if IN_BROWSER:
        _note = ('Uses your own Anthropic API key. It stays in this browser tab and is sent only to api.anthropic.com; '
                 'nothing is stored. Each rule takes up to 3 Claude calls (a few cents). The 9,540 test structures (6 MB) '
                 'download the first time. Takes about 30–90 s.')
        _ui = mo.vstack([new_rule, api_key, write_btn, mo.md(f"<span style='color:#55534e;font-size:12px'>{_note}</span>")])
    else:
        _note = (f"LLM route: {_b[0]}{' (no Claude CLI or API key here: run the repository locally to write new rules)' if _b[0] == 'cache' else ''}"
                 '. Takes about 15–60 s.')
        _ui = mo.vstack([new_rule, mo.hstack([write_btn, mo.md(f"<span style='color:#55534e;font-size:12px'>{_note}</span>")],
                                             justify='start')])
    _ui
    return new_rule, write_btn


@app.cell
async def _(IN_BROWSER, ROOT, api_key, mo, new_rule, write_btn):
    mo.stop(not write_btn.value or not new_rule.value.strip())
    import html as _h
    import re as _re2
    from tsso.author import author, author_async
    _name = 'user_' + _re2.sub(r'[^a-z0-9]+', '_', new_rule.value.lower()).strip('_')[:30]
    _save = ROOT / 'tsso' / 'checks_user'

    def _fail(msg):
        mo.stop(True, mo.callout(mo.Html(f'<b>Could not write the rule.</b> {_h.escape(msg)}'), kind='danger'))

    if IN_BROWSER:
        if not api_key.value.strip():
            _fail('Paste your Anthropic API key first (console.anthropic.com → API keys).')
        from pyodide.http import pyfetch as _fetch_r
        from tsso.llm import ask_async
        _train = ROOT / 'data' / 'rdb7_train_reference.json.gz'
        if not _train.exists():
            with mo.status.spinner(title='Downloading the 9,540 reference transition states (6 MB, first time only)...'):
                _r = await _fetch_r('https://raw.githubusercontent.com/tammy357/ts-second-opinion/main/data/rdb7_train_reference.json.gz')
                if not _r.ok:
                    _fail('Could not download the reference transition states from GitHub.')
                _train.parent.mkdir(parents=True, exist_ok=True)
                _train.write_bytes(await _r.bytes())
        _key = api_key.value.strip()
        try:
            with mo.status.spinner(title='Claude is writing the check; testing it on 9,540 real transition states...') as _sp:
                _out = await author_async(
                    new_rule.value.strip(), lambda _p: ask_async(_p, _key, _fetch_r), name=_name, save_dir=_save,
                    on_attempt=lambda _a: _sp.update(subtitle=f"Attempt {_a['attempt']}: accepts {100 * _a['pass_rate']:.1f}% "
                                                              f"of real TSs{'; kept' if _a['accepted'] else '; asking Claude to revise'}"))
        except Exception as _e:
            _fail(str(_e))
    else:
        with mo.status.spinner(title='Claude is writing the check; testing it on 9,540 real transition states...'):
            _out = author(new_rule.value.strip(), name=_name, verbose=False, save_dir=_save)
    _s = _out['stats']
    _steps = [mo.Html(f"<div style='border-left:4px solid {'#137333' if _a['accepted'] else '#b3261e'};padding:4px 12px'>"
                      f"<b>Attempt {_a['attempt']}</b> · accepts {100 * _a['pass_rate']:.1f}% of real TSs (needs ≥ 99%) · catches "
                      f"{100 * _a['rejects_mirror_images']:.1f}% of mirror images and {100 * _a['rejects_noisy_geometries']:.1f}% of "
                      f"distorted TSs · <b>{'kept' if _a['accepted'] else 'rejected'}</b></div>")
              for _a in _out.get('attempt_log', [])]
    mo.vstack([
        mo.md(f"**{'✓ Accepted' if _out['accepted'] else '✕ Rejected'}** after {_out['attempts']} attempt(s): accepts "
              f"{100 * _s['pass_rate']:.1f}% of real TSs, catches {100 * _s['rejects_mirror_images']:.1f}% of mirror images "
              f"and {100 * _s['rejects_noisy_geometries']:.1f}% of distorted ones."
              + ('' if _out['accepted'] else ' The gate did its job: this rule is not used.'))]
        + _steps + [mo.accordion({'Code Claude wrote': mo.md(f"```python\n{_out['source']}\n```")})])
    return


@app.cell
def _(mo):
    target = mo.ui.slider(steps=[2, 3, 4, 5, 6, 8, 10, 12, 15, 20], value=5, label='Target error rate (%)', show_value=True)
    count = mo.ui.radio({'geometry errors (what matters for the barrier)': 'geometry',
                         'geometry or handedness': 'geometry_or_handedness'},
                        value='geometry errors (what matters for the barrier)', label='Count as wrong')
    mo.vstack([mo.md('## 3 · How much can you trust?'),
               mo.md('Conformal selection turns the triage into a guarantee: choose an error rate, and it picks which '
                     'reactions to trust so that, on average, at most that share of them are wrong. Calibrated on half of '
                     'the 1,194 test reactions, tested on the other half, 2,000 times.'),
               mo.hstack([target, count], justify='start', gap=2)])
    return count, target


@app.cell
def _(cert, count, mo, target):
    _d = next(d for d in cert[count.value]['conformal'] if abs(d['target'] - target.value / 100) < 1e-9)
    mo.Html(f"<div style='border:1px solid #e3e2de;border-radius:12px;padding:16px 18px;background:#fff'>"
            f"<div style='font-size:15px'>At a <b>{target.value}%</b> target, you can trust</div>"
            f"<div style='font-size:40px;font-weight:750;line-height:1.1;margin:4px 0'>{100 * _d['mean_share_trusted']:.0f}% of reactions</div>"
            f"<div style='color:#55534e'>and on average {100 * _d['mean_error_among_trusted']:.1f}% of those were wrong "
            f"(in 95% of splits at most {100 * _d['error_among_trusted_95th_percentile']:.1f}%). The guarantee assumes new "
            f"reactions look like the calibration ones; recalibrate for a new generator or new chemistry "
            f"(<code>tsso certify</code>, or <code>tsso.certify</code> in Python).</div></div>")
    return


@app.cell
def _(ROOT, json, mo):
    plan_demo = json.load(open(ROOT / 'results' / 'plan_demo.json'))['reactions']
    plan_ev = json.load(open(ROOT / 'results' / 'plan_evaluation.json'))
    plan_source = mo.ui.radio({'A batch drawn from the benchmark': 'bench',
                               'My own verdicts.csv (written by tsso batch)': 'own'},
                              value='A batch drawn from the benchmark', label='Which reactions?')
    plan_budget = mo.ui.slider(start=0, stop=30, step=1, value=5, label='DFT runs you can afford', show_value=True)
    plan_n = mo.ui.slider(start=10, stop=200, step=10, value=40, label='Reactions in the batch', show_value=True)
    plan_draw = mo.ui.button(value=0, on_click=lambda v: v + 1, label='Draw another batch')
    plan_file = mo.ui.file(filetypes=['.csv'], label='verdicts.csv')
    plan_goal = mo.ui.radio({'Find the wrong guesses (most disputed first)': 'find_errors',
                             'Finish as many TSs as possible (least disputed first)': 'finish_ts'},
                            value='Find the wrong guesses (most disputed first)', label='What are the runs for?')
    plan_audit = mo.ui.slider(start=0, stop=30, step=1, value=0, show_value=True,
                              label='Of those, runs for a random audit of trusted reactions')
    plan_reveal = mo.ui.switch(label='Show what the reference TS says about this plan (benchmark only; never used to make it)',
                               value=False)
    mo.vstack([mo.md('## 3b · Where should the DFT go?'),
               mo.md('You have many reactions and only a few DFT runs. Set the budget and get a plan: which reactions to '
                     'run, which to trust, which to hold back and which to re-generate. The plan is a fixed rule, not an '
                     'AI judgement: the same reactions and budget always give the same plan. A lighter page with the '
                     'same planner, quicker on a phone: [the DFT budget planner](https://tammy357.github.io/ts-second-opinion/planner/).'),
               plan_source])
    return (plan_audit, plan_budget, plan_demo, plan_draw, plan_ev, plan_file, plan_goal, plan_n, plan_reveal,
            plan_source)


@app.cell
def _(mo, plan_audit, plan_budget, plan_draw, plan_file, plan_goal, plan_n, plan_source):
    _own = mo.vstack([plan_file,
                      mo.md("<span style='color:#55534e;font-size:12px'>Make it with <code>tsso batch my_reactions/</code> "
                            "(see “Check your own reaction” for the file layout). Only the table is read here: ids, "
                            "verdicts and disagreement values, no structures.</span>")])
    mo.vstack([mo.hstack([plan_budget] + ([_own] if plan_source.value == 'own' else [plan_n, plan_draw]), justify='start', gap=2),
               mo.accordion({'More choices: what the runs are for, and auditing the trusted reactions': mo.vstack([
                   plan_goal, plan_audit,
                   mo.md("<span style='color:#55534e;font-size:12px'>Model disagreement cannot see an error that every "
                         "model makes. A random audit can: it checks trusted reactions drawn by lot, and the outcomes give "
                         "an exact upper bound on how many of the other trusted reactions are wrong. Few audits give a "
                         "wide bound, and each one is a run not spent on a doubtful reaction.</span>")])})])
    return


@app.cell
def _(mo, np, plan_audit, plan_budget, plan_demo, plan_draw, plan_ev, plan_file, plan_goal, plan_n, plan_reveal,
      plan_source):
    from tsso.plan import (plan_dft_budget as _make, explain_plan as _explain, rows_from_csv_text as _read,
                           table_rows as _table, tiles_html as _tiles, review_results as _review)
    _KEEP = ('id', 'verdict', 'disagreement_A', 'endpoint_distance_A', 'mirror_repaired', 'rules_broken', 'error')
    if plan_source.value == 'own':
        mo.stop(not plan_file.value, mo.callout(mo.md('Add your `verdicts.csv` to see a plan for your own reactions.'), kind='info'))
        _picked = _read(plan_file.contents().decode('utf-8-sig', errors='replace'))
        plan_truth = None
    else:
        _idx = np.random.default_rng(plan_draw.value + 1).choice(len(plan_demo), plan_n.value, replace=False)
        _picked = [plan_demo[_k] for _k in sorted(_idx)]
        plan_truth = {_r['id']: _r for _r in _picked}
    plan_rows = [{_k: _r.get(_k) for _k in _KEEP} for _r in _picked]      # the reference columns stop here
    plan_now = _make(plan_rows, plan_budget.value, goal=plan_goal.value, audit=min(plan_audit.value, plan_budget.value),
                     seed=plan_draw.value)
    mo.stop('error' in plan_now, mo.callout(mo.md(f"**Could not make a plan.** {plan_now.get('error')}"), kind='danger'))
    _b40 = next(_x for _x in plan_ev['B_batches'] if _x['batch_size'] == 40)
    _parts = [mo.Html(_tiles(plan_now)),
              mo.callout(mo.md('**In plain words** (written by a template from the plan, not by an AI): ' + _explain(plan_now)),
                         kind='neutral'),
              mo.ui.table(_table(plan_now, plan_truth if plan_reveal.value else None), selection=None, page_size=8)]
    if plan_truth is not None:
        _parts.append(plan_reveal)
        if plan_reveal.value:
            _run = [_i['id'] for _i in plan_now['plan'] if _i['action'] == 'run_dft' and not _i.get('audit')]
            _tru = [_i['id'] for _i in plan_now['plan'] if _i['action'] == 'trust']
            _can = [_i['id'] for _i in plan_now['plan'] if _i['action'] in ('run_dft', 'trust', 'hold')]
            _hit = sum(plan_truth[_i]['geometry_wrong'] for _i in _run)
            _rand = len(_run) * sum(plan_truth[_i]['geometry_wrong'] for _i in _can) / max(len(_can), 1)
            _missed = sum(plan_truth[_i]['geometry_wrong'] for _i in _tru)
            _parts.append(mo.callout(mo.md(
                f"**Against the reference TS, for this batch:** {_hit} of the {len(_run)} reactions picked for DFT really "
                f"had a wrong geometry (D-MAE above 0.2 Å); picking {len(_run)} at random would find {_rand:.1f} on "
                f"average. Among the {len(_tru)} trusted reactions, {_missed} had a wrong geometry: errors this plan "
                f"cannot find, because the models agreed on them."), kind='info'))
            if plan_now['audited']:
                _rev = _review(plan_now, {_i: 'wrong' if plan_truth[_i]['geometry_wrong'] or plan_truth[_i]['handedness_wrong']
                                          else 'right' for _i in plan_now['run_dft']})['trusted_reactions']
                _parts.append(mo.callout(mo.md(
                    f"**What the random audit would have shown:** {_rev['note']} In this batch the true number was "
                    f"{sum(plan_truth[_i]['geometry_wrong'] or plan_truth[_i]['handedness_wrong'] for _i in _tru)}."), kind='info'))
    _parts.append(mo.md(
        f"<span style='color:#55534e;font-size:12px'><b>How well does the rule work?</b> Tested afterwards against the RDB7 "
        f"reference TSs (GoFlow guesses): in {_b40['draws']:,} random batches of 40 reactions with 5 runs, "
        f"{_b40['mean_wrong_among_picked']} of the 5 picks had a wrong geometry on average, against "
        f"{_b40['mean_if_picked_at_random']} when picking at random and {_b40['mean_with_perfect_order']} with a perfect "
        f"order; in {100 * _b40['share_of_batches_where_no_pick_was_wrong']:.0f}% of batches no pick was wrong. One "
        f"generator and one dataset, so check the order on reactions you know before relying on it elsewhere "
        f"(results/plan_evaluation.json). After each run, confirm the TS with a reaction-path (IRC) calculation: in the "
        f"GFN2-xTB tests here, {sum(_v['one_imaginary_frequency_but_not_the_reference_ts'] for _v in plan_ev['E_what_the_runs_return']['gfn2_xtb']['by_verdict'].values())} "
        f"of {sum(_v['one_imaginary_frequency'] for _v in plan_ev['E_what_the_runs_return']['gfn2_xtb']['by_verdict'].values())} "
        f"optimisations that ended with one imaginary frequency were not the reference TS.</span>"))
    _csv = 'id,action,dft_order,verdict,disagreement_A,why\n' + '\n'.join(
        f"{_i['id']},{_i['action']},{_i['dft_order'] or ''},{_i['verdict'] or ''},"
        f"{'' if _i['disagreement_A'] is None else _i['disagreement_A']},\"{_i['why'].replace(chr(34), chr(39))}\""
        for _i in plan_now['plan']) + '\n'
    _parts.append(mo.download(data=_csv.encode(), filename='dft_plan.csv', label='Download the plan (.csv)'))
    mo.vstack(_parts)
    return plan_now, plan_rows


@app.cell
def _(IN_BROWSER, api_key, mo, plan_ev, plan_now, plan_rows):
    import os as _os
    from tsso import agent as _agent
    _key = api_key.value.strip() or ('' if IN_BROWSER else _os.environ.get('ANTHROPIC_API_KEY', ''))
    _tools = _agent.batch_tools(plan_rows, plan_ev)
    _turns = []                                   # plain-text history of this chat; it restarts when the batch changes

    async def _ask(messages, config):
        _q = str(messages[-1].content)
        try:
            if IN_BROWSER:
                from pyodide.http import pyfetch as _fetch
                _out = await _agent.run_async(_q, _agent.fetch_sender(_key, _fetch), _tools, list(_turns))
            else:
                import asyncio as _aio
                _out = await _aio.to_thread(_agent.run, _q, _agent.http_sender(_key), _tools, list(_turns))
        except Exception as _e:
            return f'Could not ask Claude: {_e}'
        _turns.extend([{'role': 'user', 'content': _q}, {'role': 'assistant', 'content': _out['answer'] or ''}])
        _calls = ', '.join(f"`{_s['tool']}({', '.join(f'{_k}={_v}' for _k, _v in _s['input'].items())})`" for _s in _out['steps'])
        _trace = ('Tools used: ' + _calls + '.') if _calls else ''
        _trace += ' ' + _agent.describe_numbers(_out)
        return mo.md((_out['answer'] or '(no answer)') + f"\n\n<span style='color:#55534e;font-size:12px'>{_trace}</span>")

    _rules = mo.accordion({'What the agent can and cannot do': mo.md(
        '- **It cannot choose the reactions.** It calls the same fixed planning rule you see above (for this batch and '
        'any budget you ask about) and a tool that returns the benchmark evidence. Nothing else.\n'
        '- **It does not see structures or reference answers.** Only ids, verdicts, rule names and disagreement values '
        'reach it; coordinates and SMILES are removed.\n'
        '- **It is told not to type numbers.** It writes a pointer to a field of a tool result, and the program copies '
        'the value in. Under each answer you see how many values were copied, and every number Claude typed anyway. A '
        'copied value can still be the wrong field for the sentence, so read the plan above as the record.\n'
        '- Claude is a language model and can be wrong. The plan and the plain-words summary above are made without it.')})
    _note = mo.md("<span style='color:#55534e;font-size:12px'>Uses your own Anthropic API key. " +
                  ('It stays in this browser tab and is sent only to api.anthropic.com. ' if IN_BROWSER else
                   'You can also set ANTHROPIC_API_KEY before starting the app, or run <code>tsso agent "your question"</code>. ') +
                  'Without a key nothing is missing from the plan above.</span>')
    if _key:
        _body = [mo.ui.chat(_ask, prompts=['Explain this plan to someone new to the project.',
                                           'What changes if I can afford 10 DFT runs?',
                                           'How do you know the most disputed reactions are the right ones to check?',
                                           'What can this plan not tell me?']), _rules]
        if api_key.value.strip():                  # a mistyped key must be easy to correct
            _body.append(mo.accordion({'Change your API key': mo.vstack([api_key, _note])}))
    else:
        _body = [mo.md('Ask questions about this plan in your own words. Claude calls the planning rule and explains the '
                       'result; it does not make the plan. The chat starts again when you change the batch or the budget.'),
                 api_key, _note, _rules]
    mo.vstack([mo.md('### Ask the planning agent')] + _body)
    return


@app.cell
def _(ROOT, json, mo):
    _rows = json.load(open(ROOT / 'results' / 'leaderboard.json'))['rows']
    _pc = lambda v: f'{100 * v:.1f}%'
    _td = "style='padding:6px 8px;border-bottom:1px solid #e3e2de;text-align:{}'"
    _body = ''
    for _r in _rows:
        _ours = 'TS Second Opinion' in _r['method']
        _bg = 'background:#f3f8f4;' if _ours else ''
        _sd = _r.get('sd')
        _cell = lambda k: _pc(_r[k]) + (f" ± {_pc(_sd[k])}" if _sd else '')
        _body += (f"<tr style='{_bg}'><td {_td.format('left')}>{'<b>' if _ours else ''}{_r['method']}{'</b>' if _ours else ''}</td>"
                  f"<td {_td.format('left')}>{_r['test_set']}</td><td {_td.format('right')}>{_cell('success_dmae_only')}</td>"
                  f"<td {_td.format('right')}>{_cell('handedness_correct')}</td>"
                  f"<td {_td.format('right')}><b>{_cell('success_dmae_and_handedness')}</b></td></tr>")
    _th = "style='padding:6px 8px;border-bottom:2px solid #e3e2de;color:#55534e;text-align:{}'"
    mo.vstack([mo.md('## 4 · Stereo-aware leaderboard'),
               mo.md('A guess usually counts as a success if its D-MAE is at most 0.2 Å, which cannot see handedness. '
                     'The last column counts only guesses that are close **and** correctly handed (`tsso evaluate`).'),
               mo.Html(f"<table style='width:100%;border-collapse:collapse;font-size:14px'><tr><th {_th.format('left')}>Method</th>"
                       f"<th {_th.format('left')}>Test set</th><th {_th.format('right')}>Success (D-MAE ≤ 0.2 Å)</th>"
                       f"<th {_th.format('right')}>Correct handedness</th><th {_th.format('right')}>Success with correct handedness</th></tr>"
                       f"{_body}</table>"),
               mo.md('Handedness stays at 82–85% correct for every model size, so a bigger model does not fix it. '
                     'Nor is it only GoFlow: on Transition1x, an independent study (ReCurveflow, 2026) found that MolGen, '
                     'GoFlow and TSDiff lose 0.15–0.35 Å of RMSD once mirror images are not allowed. '
                     'Add your model with `tsso evaluate` (see CONTRIBUTING.md).')])
    return


@app.cell
def _(ROOT, mo):
    pred_in = mo.ui.file(filetypes=['.xyz'], label='Predictions .xyz')
    refs_in = mo.ui.file(filetypes=['.xyz'], label='Reference TSs .xyz')
    rxns_in = mo.ui.file(filetypes=['.smi', '.txt'], label='Reaction SMILES (.smi)')
    eval_order = mo.ui.dropdown({'by atom-map number': 'map', 'in the order of the SMILES': 'smiles'},
                                value='by atom-map number', label='Atoms in my files are listed')
    eval_btn = mo.ui.run_button(label='Score my model', kind='success')
    eval_demo = mo.ui.run_button(label='Try it: 200 GoFlow predictions')
    _d = ROOT / 'examples' / 'evaluate'
    _files = mo.hstack([mo.download(data=(_d / f).read_bytes(), filename=f, label=f)
                        for f in ('predictions.xyz', 'references.xyz', 'reactions.smi')], justify='start')
    mo.vstack([
        mo.md('### Score your own TS model'),
        mo.md('Upload your test-set predictions and the reference TSs as multi-frame `.xyz` files (one frame per '
              'reaction, same order) plus one atom-mapped reaction SMILES per line. You get the usual success rate '
              'and the stereo-aware one, ready to report. Nothing leaves your computer.'),
        mo.hstack([pred_in, refs_in, rxns_in], justify='start'), eval_order, mo.hstack([eval_btn, eval_demo], justify='start'),
        mo.accordion({'The example files': _files})])
    return eval_btn, eval_demo, eval_order, pred_in, refs_in, rxns_in


@app.cell
def _(ROOT, eval_btn, eval_demo, eval_order, mo, pred_in, refs_in, rxns_in):
    import html as _he
    from tsso.service import evaluate_files as _evaluate_files
    _txt = lambda _b: _b.decode('utf-8-sig', errors='replace')
    if eval_demo.value:
        _d = ROOT / 'examples' / 'evaluate'
        _p, _r, _s, _o, _who = ((_d / 'predictions.xyz').read_text(), (_d / 'references.xyz').read_text(),
                                (_d / 'reactions.smi').read_text(), 'map', 'GoFlow, model 1 (first 200 RDB7 test reactions)')
    elif eval_btn.value:
        if not (pred_in.value and refs_in.value and rxns_in.value):
            mo.stop(True, mo.callout(mo.md('Please add all three files.'), kind='warn'))
        _p, _r, _s, _o, _who = (_txt(pred_in.contents()), _txt(refs_in.contents()), _txt(rxns_in.contents()),
                                eval_order.value, 'Your model')
    else:
        mo.stop(True)
    _smiles = [_ln.split()[0] for _ln in _s.splitlines() if _ln.strip()]
    try:
        _res = _evaluate_files(_p, _r, _smiles, _o)
    except ValueError as _e:
        _res = {'error': str(_e)}
    if 'error' in _res:
        mo.stop(True, mo.callout(mo.Html(f'<b>Could not score these files.</b> {_he.escape(_res["error"])}'), kind='danger'))
    _pc = lambda _v: f'{100 * _v:.1f}%'
    _tile = lambda _v, _l: (f"<div style='flex:1;min-width:190px;padding:12px 14px;border:1px solid #e3e2de;border-radius:12px;"
                            f"background:#fff'><div style='font-size:26px;font-weight:750'>{_v}</div>"
                            f"<div style='color:#55534e;font-size:13px;margin-top:4px'>{_l}</div></div>")
    _row = (f"| {_who} | {_res['n']} | {_pc(_res['success_dmae_only'])} | {_pc(_res['handedness_correct'])} | "
            f"{_pc(_res['success_dmae_and_handedness'])} |")
    mo.vstack([
        mo.Html("<div style='display:flex;gap:12px;flex-wrap:wrap'>"
                + _tile(_pc(_res['success_dmae_only']), f"success by the usual score (D-MAE ≤ {_res['threshold_A']} Å), {_res['n']} reactions")
                + _tile(_pc(_res['success_dmae_and_handedness']), 'success that is also correctly handed')
                + _tile(_pc(_res['wrong_handed_counted_as_success']), 'wrong-handed guesses the usual score counts as a success')
                + "</div>"),
        mo.md(f"Mean D-MAE {_res['mean_dmae_A']:.3f} Å · mean RMSD with the mirror allowed {_res['mean_rmsd_mirror_allowed_A']:.3f} Å "
              f"(what `ignore_chirality=True` reports) · without it {_res['mean_rmsd_A']:.3f} Å."),
        mo.accordion({'A leaderboard row to paste into a paper or a pull request': mo.md(
            '```markdown\n| Method | Reactions | Success (D-MAE ≤ 0.2 Å) | Correct handedness | Success with correct handedness |\n'
            '| --- | --- | --- | --- | --- |\n' + _row + '\n```')})])
    return


@app.cell
def _(mo):
    _rows = [('GoFlow', 0.3320, 0.6111), ('MolGen', 0.2748, 0.6240), ('TSDiff', 0.4110, 0.5563), ('MEPIN', 0.3788, 0.3944),
             ('React-OT', 0.3181, 0.3195), ('FragmentFlow', 0.2947, 0.2952), ('OA-ReactDiff', 0.2790, 0.2795),
             ('ReCurveflow', 0.1423, 0.1430)]
    _td = "style='padding:6px 8px;border-bottom:1px solid #e3e2de;text-align:{}'"
    _body = ''.join(
        f"<tr><td {_td.format('left')}>{_m}</td><td {_td.format('right')}>{_a:.2f}</td><td {_td.format('right')}>{_b:.2f}</td>"
        f"<td {_td.format('left')}><div style='display:flex;align-items:center;gap:8px'><div style='height:10px;width:{max(2, 400 * (_b - _a)):.0f}px;"
        f"background:{'#d93025' if _b - _a > 0.1 else '#9aa0a6'};border-radius:3px'></div><span>+{_b - _a:.2f} Å</span></div></td></tr>"
        for _m, _a, _b in _rows)
    _th = "style='padding:6px 8px;border-bottom:2px solid #e3e2de;color:#55534e;text-align:{}'"
    mo.vstack([
        mo.md('## 5 · Beyond one model and one dataset'),
        mo.md('### How it differs from what exists'),
        mo.Html("<table style='width:100%;border-collapse:collapse;font-size:13px'>"
                + "<tr>" + ''.join(f"<th style='text-align:{'left' if _k == 0 else 'center'};padding:6px 8px;border-bottom:2px solid #e3e2de;color:#55534e'>{_h}</th>"
                                   for _k, _h in enumerate(['', 'Sees a wrong-handed TS?', 'Any generator\'s existing output?', 'Repairs it?',
                                                            'Says what to trust, at a stated error rate?', 'Audits data and metrics?'])) + "</tr>"
                + ''.join("<tr" + (" style='background:#f3f8f4;font-weight:600'" if _row[0].startswith('TS Second') else '') + ">"
                          + ''.join(f"<td style='text-align:{'left' if _k == 0 else 'center'};padding:6px 8px;border-bottom:1px solid #e3e2de'>{_c}</td>"
                                    for _k, _c in enumerate(_row)) + "</tr>"
                          for _row in [('Usual scores (D-MAE, RMSD with the mirror allowed)', '✕', '✓', '✕', '✕', '✕'),
                                       ('DFT frequency check', '✕ (a mirror image passes)', '✓', '✕', '✕', '✕'),
                                       ('FK-Flow: steers GoFlow while it generates', '✓', '✕ (inside one model)', 'prevents', '—', '—'),
                                       ('RitS: stereo-aware generator (2026)', '✓', '✕ (its own model)', 'prevents', '—', '—'),
                                       ('TS Second Opinion', '✓', '✓', '✓ (whole mirror images)', '✓ (conformal selection)', '✓')])
                + "</table>"),
        mo.md("<span style='color:#55534e;font-size:12px'>Complementary, not competing: a stereo-aware generator makes fewer "
              "errors, and TS Second Opinion catches what any generator still gets wrong, before DFT is spent.</span>"),
        mo.md('### The blind spot is field-wide'),
        mo.md('On another dataset (Transition1x), an independent 2026 study compared eight TS generators with RMSD computed '
              'two ways. Three get much worse once a guess may no longer be matched to its mirror image: their guesses '
              'have handedness errors that the usual, mirror-allowing score hides. TS Second Opinion works on any of them.'),
        mo.Html(f"<table style='width:100%;border-collapse:collapse;font-size:14px'><tr><th {_th.format('left')}>Generator</th>"
                f"<th {_th.format('right')}>RMSD, mirror allowed (Å)</th><th {_th.format('right')}>Mirror not allowed (Å)</th>"
                f"<th {_th.format('left')}>Hidden by the usual score</th></tr>{_body}</table>"),
        mo.md("<span style='color:#55534e;font-size:12px'>Native split, means over five seeds, from Table 1 of "
              "[ReCurveflow (Baek, Gim & Kang, arXiv:2608.20869, 2026)](https://arxiv.org/abs/2608.20869). Not our "
              "measurements.</span>")])
    return


@app.cell
def _(mo):
    from tsso.mirror_test import TEMPLATE as _TEMPLATE
    metric_pick = mo.ui.dropdown({'D-MAE (distance matrices)': 'dmae',
                                  'RMSD, mirror allowed (ignore_chirality=True)': 'rmsd_mirror_allowed',
                                  'RMSD, proper rotations only': 'rmsd_proper_rotations',
                                  'My own metric (edit the code below)': 'custom'},
                                 value='D-MAE (distance matrices)', label='Metric')
    metric_code = mo.ui.code_editor(value=_TEMPLATE, language='python', min_height=120)
    mirror_btn = mo.ui.run_button(label='Run the mirror test', kind='success')
    mo.vstack([
        mo.md('### Does your metric see handedness? The mirror test'),
        mo.md('Each of the 447 RDB7 reference TSs with a stereocentre is scored against its own mirror image, which is the '
              'TS of a different reaction. A metric that calls these pairs identical cannot see handedness errors. Pick a '
              'metric, or write your own; it runs in your browser.'),
        mo.hstack([metric_pick, mirror_btn], justify='start'),
        mo.accordion({'My own metric': metric_code})])
    return metric_code, metric_pick, mirror_btn


@app.cell
def _(metric_code, metric_pick, mirror_btn, mo):
    mo.stop(not mirror_btn.value)
    import html as _hm
    from tsso.mirror_test import BUILT_IN as _BUILT_IN, compile_metric as _compile_metric, run_mirror_test as _run
    try:
        _fn = _compile_metric(metric_code.value) if metric_pick.value == 'custom' else _BUILT_IN[metric_pick.value]
        _r = _run(_fn)
    except Exception as _e:
        mo.stop(True, mo.callout(mo.Html(f'<b>Could not run this metric.</b> {_hm.escape(str(_e))}'), kind='danger'))
    _txt = (f"**Blind to handedness:** it scores {_r['scored_as_identical']} of {_r['n']} mirror images as identical "
            f"(score below 0.01; median {_r['median_score']:.3f}). Report a handedness check alongside it (`tsso evaluate`)."
            if not _r['sees_handedness'] else
            f"**Sees handedness:** only {_r['scored_as_identical']} of {_r['n']} mirror images score as identical "
            f"(median score {_r['median_score']:.2f}).")
    mo.callout(mo.md(_txt), kind='warn' if not _r['sees_handedness'] else 'success')
    return


@app.cell
def _(ROOT, mo):
    aud_smi = mo.ui.file(filetypes=['.smi', '.txt'], label='Reaction SMILES (.smi)')
    aud_r = mo.ui.file(filetypes=['.xyz'], label='Reactants .xyz')
    aud_p = mo.ui.file(filetypes=['.xyz'], label='Products .xyz')
    aud_order = mo.ui.dropdown({'by atom-map number': 'map', 'in the order of the SMILES': 'smiles'},
                               value='by atom-map number', label='Atoms in my files are listed')
    aud_btn = mo.ui.run_button(label='Audit my dataset', kind='success')
    aud_demo = mo.ui.run_button(label='Try it: 150 RDB7 reactions')
    _d = ROOT / 'examples' / 'audit'
    _files = mo.hstack([mo.download(data=(_d / f).read_bytes(), filename=f, label=f)
                        for f in ('reactions.smi', 'reactants.xyz', 'products.xyz')], justify='start')
    mo.vstack([
        mo.md('### Audit your own reaction dataset'),
        mo.md('Drop in a reaction dataset: one atom-mapped SMILES per line, and the reactants and products as multi-frame '
              '`.xyz` files in the same order. It lists every reaction whose geometry contradicts its own SMILES. '
              'Nothing leaves your computer.'),
        mo.hstack([aud_smi, aud_r, aud_p], justify='start'), aud_order, mo.hstack([aud_btn, aud_demo], justify='start'),
        mo.accordion({'The example files': _files})])
    return aud_btn, aud_demo, aud_order, aud_p, aud_r, aud_smi


@app.cell
def _(ROOT, aud_btn, aud_demo, aud_order, aud_p, aud_r, aud_smi, mo):
    import csv as _csv, html as _ha, io as _io
    from tsso.service import audit_files as _audit_files
    _t = lambda _b: _b.decode('utf-8-sig', errors='replace')
    if aud_demo.value:
        _d = ROOT / 'examples' / 'audit'
        _args = ((_d / 'reactions.smi').read_text(), (_d / 'reactants.xyz').read_text(), (_d / 'products.xyz').read_text(), 'map')
    elif aud_btn.value:
        if not (aud_smi.value and aud_r.value and aud_p.value):
            mo.stop(True, mo.callout(mo.md('Please add all three files.'), kind='warn'))
        _args = (_t(aud_smi.contents()), _t(aud_r.contents()), _t(aud_p.contents()), aud_order.value)
    else:
        mo.stop(True)
    try:
        _res = _audit_files(*_args)
    except ValueError as _e:
        _res = {'error': str(_e)}
    if 'error' in _res:
        mo.stop(True, mo.callout(mo.Html(f'<b>Could not audit these files.</b> {_ha.escape(_res["error"])}'), kind='danger'))
    _rows = [{'reaction (line)': _f['reaction'], 'structure': _i['side'], 'atoms': _i['atoms'],
              'distance (Å)': _i['distance_A'], 'problem': _i['kind']} for _f in _res['flagged'] for _i in _f['issues']]
    _buf = _io.StringIO(); _w = _csv.writer(_buf); _w.writerow(['reaction_line', 'structure', 'atoms', 'distance_A', 'problem'])
    for _r in _rows:
        _w.writerow(list(_r.values()))
    _skip = (f" {len(_res['skipped'])} could not be read (first: line {_res['skipped'][0]['reaction']}: "
             f"{_res['skipped'][0]['reason'][:120]})." if _res['skipped'] else '')
    mo.vstack([
        mo.callout(mo.md(f"**{_res['reactions_flagged']} of {_res['reactions_checked']} reactions** have a structure whose "
                         f"bonding contradicts the SMILES.{_skip}"), kind='warn' if _res['reactions_flagged'] else 'success'),
        mo.ui.table(_rows, selection=None, page_size=8) if _rows else mo.md(''),
        mo.download(data=_buf.getvalue().encode(), filename='audit.csv', label='Download the list (.csv)') if _rows else mo.md('')])
    return


@app.cell
def _(ROOT, json, mo):
    _f = ROOT / 'results' / 'dft_summary.json'
    mo.stop(not _f.exists())
    _d = json.load(open(_f))
    _mk = {True: '✓', False: '✕'}
    _parts = [mo.md('### New DFT calculations'),
              mo.md("To go beyond retrospective numbers, we optimised guesses to transition states with **DFT** "
                    "(ωB97X/def2-SVP in PySCF, the functional family of RDB7's reference calculations, with a Sella saddle "
                    "search) and computed analytic frequencies.")]
    _fig = ROOT / 'results' / 'fig_dft.png'
    if _fig.exists():
        _parts.append(mo.image(_fig.read_bytes(), width=700))
    for _m in _d['mirror']:
        _parts.append(mo.md(
            f"**Reaction {_m['reaction_id']}: a DFT frequency check accepts the mirror image.** The unrepaired and the repaired "
            f"guess both optimise to transition states with {'one imaginary frequency each' if _m['both_first_order_saddles'] else 'the frequencies shown'} "
            f"({_m['imaginary_cm1'][0]} and {_m['imaginary_cm1'][1]} cm⁻¹), {_m['energy_difference_kcal']:.4f} kcal/mol apart. "
            f"Handedness: unrepaired {_mk[_m['unrepaired_handedness_correct']]}, repaired {_mk[_m['repaired_handedness_correct']]}."))
    _td = "style='padding:6px 8px;border-bottom:1px solid #e3e2de;text-align:{}'"
    _th = "style='padding:6px 8px;border-bottom:2px solid #e3e2de;color:#55534e;text-align:{}'"
    _names = {'green': '✓ trust', 'amber': '! check with DFT', 'red': '✕ re-generate'}
    if _d['by_verdict']:
        _body = ''.join(f"<tr><td {_td.format('left')}>{_names[_v]}</td><td {_td.format('right')}><b>{_x['found_the_reference_ts']} of {_x['n']}</b></td>"
                        f"<td {_td.format('right')}>{_x['first_order_saddle']} of {_x['n']}</td></tr>"
                        for _v, _x in sorted(_d['by_verdict'].items(), key=lambda _kv: ['green', 'amber', 'red'].index(_kv[0])))
        _parts += [mo.md('**Do the verdicts hold at DFT level?** Recommended guesses optimised with DFT:'),
                   mo.Html(f"<table style='width:100%;border-collapse:collapse;font-size:14px'><tr><th {_th.format('left')}>Verdict</th>"
                           f"<th {_th.format('right')}>Found the reference TS</th><th {_th.format('right')}>First-order saddle point</th></tr>{_body}</table>"),
                   mo.md("<span style='color:#55534e;font-size:12px'>Found the reference TS: one imaginary frequency, within 0.2 Å "
                         "(D-MAE) of the RDB7 TS, right handedness. The first trusted and check-with-DFT reactions by id and all six re-generate "
                         "reactions in the test set; a small sample, not a random one. scripts/dft_prospective.py.</span>")]
        _red = [_x for _x in _d['reactions'] if _x['verdict'] == 'red']
        _passed = [_x for _x in _red if _x['converged'] and _x['n_imaginary'] == 1 and not _x['found_the_reference_ts']]
        if _passed:
            _parts.append(mo.callout(mo.md(
                f"**{len(_passed)} of {len(_red)} re-generate guesses still pass a DFT frequency check** (one imaginary frequency "
                f"after a DFT optimisation), yet none of them is the reference TS: "
                + '; '.join(f"reaction {_x['reaction_id']}: {'wrong handedness' if not _x['handedness_correct'] else 'wrong geometry'}, "
                            f"D-MAE {_x['dmae_to_reference_ts_A']:.2f} Å" for _x in _passed)
                + '. The stereo and geometry rules caught them before any DFT was spent.'), kind='warn'))
    mo.vstack(_parts)
    return


@app.cell
def _(mo):
    _rows = [('✓ trust', '23 of 30 (77%)', '28 of 30', '0.07 Å'), ('! check with DFT', '18 of 30 (60%)', '29 of 30', '0.18 Å'),
             ('✕ re-generate', '0 of 6 (0%)', '5 of 6', '0.32 Å')]
    _td = "style='padding:6px 8px;border-bottom:1px solid #e3e2de;text-align:{}'"
    _th = "style='padding:6px 8px;border-bottom:2px solid #e3e2de;color:#55534e;text-align:{}'"
    mo.vstack([
        mo.md('### A larger sample with GFN2-xTB'),
        mo.md('We also optimised guesses for 106 reactions with GFN2-xTB (a faster, semi-empirical quantum-chemistry '
              'method, not DFT) and computed their frequencies.'),
        mo.md('**A mirror image passes a frequency check.** In 34 of 40 mirror-repaired reactions, the unrepaired and the '
              'repaired guess optimised to transition states with the same energy (within 0.01 kcal/mol) and the same '
              'imaginary frequency (within 6 cm⁻¹). The unrepaired one kept the wrong handedness in all 40.'),
        mo.md('**The verdicts hold after optimisation.** Share of recommended guesses that optimised to the reference TS '
              '(one imaginary frequency, within 0.2 Å of the DFT TS, right handedness):'),
        mo.Html(f"<table style='width:100%;border-collapse:collapse;font-size:14px'><tr><th {_th.format('left')}>Verdict</th>"
                f"<th {_th.format('right')}>Found the reference TS</th><th {_th.format('right')}>First-order saddle point</th>"
                f"<th {_th.format('right')}>Median D-MAE to the DFT TS</th></tr>"
                + ''.join(f"<tr><td {_td.format('left')}>{_a}</td><td {_td.format('right')}><b>{_b}</b></td>"
                          f"<td {_td.format('right')}>{_c}</td><td {_td.format('right')}>{_d}</td></tr>" for _a, _b, _c, _d in _rows)
                + "</table>"),
        mo.md("<span style='color:#55534e;font-size:12px'>Five of the six re-generate guesses still reached a saddle point "
              "with one imaginary frequency, so a frequency check would have accepted them; none was the reference TS. "
              "First 30 reactions by id per verdict (all 6 re-generate); scripts/xtb_prospective.py.</span>")])
    return


@app.cell
def _(mo):
    mo.md("""### Also in this section of the project

- **Data audit.** In 51 of the 10,734 RDB7 reactions used here (0.5%), the product geometry's bonding contradicts the
  product SMILES (for example, a hydrogen on a different carbon). Example 1093 above is one; uploads get the same check.
  The list: `tsso audit` or results/rdb7_audit.csv.
- **Partial flips.** Inverting only the wrong centre (the experimental button above, on example 5877) fixed handedness in
  40 of 49 single GoFlow guesses and broke none, but 41 of the 49 had other geometry errors, so the pipeline still says
  re-generate.
- **Score any generator** with the panel under the leaderboard, or `tsso evaluate`.
- **Literature, via Valency MCP Bond.** With Valency connected, the `/second-opinion` agent adds related reading to
  each report (results/second_opinion_report.md). Its scan found that the closest prior work makes *generation*
  stereo-aware (RitS, ChemRxiv 2026; FK-Flow); none checks and repairs any generator's output afterwards.""")
    return


@app.cell
def _(ROOT, mo):
    mo.vstack([
        mo.md('## 6 · Results'),
        mo.hstack([mo.image((ROOT / 'results' / 'fig_final_answer.png').read_bytes(), width=470),
                   mo.image((ROOT / 'results' / 'fig_certify.png').read_bytes(), width=560)], widths='equal'),
        mo.image((ROOT / 'results' / 'fig_risk_coverage.png').read_bytes(), width=760),
        mo.md("<span style='color:#55534e;font-size:12px'>Mostly retrospective: GoFlow's released predictions for the 1,194 RDB7 "
              "test reactions; rules were gated only on the 9,540 training reactions; plus the new DFT and GFN2-xTB "
              "calculations in section 5. The GoFlow paper notes that D-MAE "
              "misses chirality errors, and FK-Flow (Mark, Galustian, Kovar & Heid, 2025) measured them and fixed them by "
              "steering generation. TS Second Opinion works after generation, on any model's output, and adds repair, a "
              "stated error rate (conformal selection) and agent tools. Code: github.com/tammy357/ts-second-opinion (MIT).</span>")])
    return


if __name__ == "__main__":
    app.run()

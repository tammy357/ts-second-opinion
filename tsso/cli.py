"""tsso: command-line interface for TS Second Opinion.

  tsso triage 3509 [--score]        triage one RDB7 test reaction
  tsso list --verdict red            list reactions by verdict
  tsso rules                         list rules and their gate results
  tsso gate "rule text" check.py     test a rule check against 9,540 real TSs
  tsso author "rule text"            let Claude write the check and iterate until the gate accepts it
  tsso check --reactant r.xyz --product p.xyz guesses.xyz [--smiles "<mapped rxn>"]
                                     triage your own reaction from any generator (multi-frame xyz is fine); without
                                     --smiles, bonds and stereocentres are read from the geometries
  tsso batch my_reactions/ --out tsso_batch
                                     triage a folder of reaction folders (or a CSV) into one verdict table
  tsso plan tsso_batch --budget 5    say where a fixed number of DFT runs should go (a fixed rule; omit the folder to
                                     try it on the RDB7 benchmark with --sample 40 --evaluate)
                                     --goal finish_ts, --audit N (random audits of trusted reactions), --results runs.csv
  tsso irc-check --reactant r.xyz --product p.xyz --forward f.xyz --backward b.xyz [--smiles ...]
                                     after a DFT run: does the reaction path join this reactant to this product,
                                     with the right handedness?
  tsso agent "question"              ask the planning agent in your own words (needs ANTHROPIC_API_KEY)
  tsso evaluate preds.xyz refs.xyz reactions.smi
                                     stereo-aware evaluation of any TS generator's test-set predictions
  tsso certify --target 0.05         certified trust: which guesses to trust at a target average error rate
                                     (the guarantee assumes new reactions resemble the calibration set)
  tsso orca 3509                     write an ORCA TS-optimisation input
  tsso summary                       headline results
  tsso mcp                           run as an MCP server for agents (Claude Code, Claude Desktop, Cursor)
  tsso mcp-config [--client ...]     print the settings that connect an agent app to the MCP server
  tsso skill --install               install the agent skill for Claude Code (~/.claude/skills)
Add --json to any command for machine-readable output.
"""
import argparse, json, sys
from pathlib import Path

ICON = {'green': '✓ TRUST', 'amber': '! CHECK WITH DFT', 'red': '✕ RE-GENERATE'}


def _print(obj, as_json):
    if as_json:
        print(json.dumps(obj, indent=2)); return
    if 'error' in obj:
        print('error:', obj['error']); sys.exit(1)
    if 'verdict' in obj and 'reasons' in obj:
        who = 'Your reaction' if obj['reaction_id'] == 'yours' else f"Reaction {obj['reaction_id']}"
        print(f"{who}: {ICON[obj['verdict']]}  ({obj['meaning']})")
        if obj.get('smiles_source', '').startswith('read from'):
            print(f"  SMILES read from the geometries: {obj['smiles']}")
            for line in obj.get('inference_notes', [])[1:]:
                print('  note:', line)
        print(f"  recommended guess: model {obj['chosen_guess']}" + ('  (mirror-repaired)' if obj['mirror_repaired'] else ''))
        for line in obj['reasons']:
            print('  -', line)
        for line in obj.get('input_warnings', []):
            print('  ! data check:', line)
        if 'score_against_reference' in obj:
            s = obj['score_against_reference']
            print(f"  vs reference (evaluation only): D-MAE {s['dmae_A']} A, stereo {'correct' if s['stereo_correct'] else 'WRONG'}")
        if obj.get('feedback_url'):
            print(f"  Was this verdict right? Tell us (opens a GitHub form, shares no structures): {obj['feedback_url']}")
        return
    print(json.dumps(obj, indent=2))


def main(argv=None):
    ap = argparse.ArgumentParser(prog='tsso', description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--json', action='store_true')
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('triage'); p.add_argument('reaction_id', type=int); p.add_argument('--score', action='store_true')
    p.add_argument('--report', help='write a single-file HTML report card here')
    p = sub.add_parser('list'); p.add_argument('--verdict'); p.add_argument('--mirror-repaired', action='store_true')
    p.add_argument('--limit', type=int, default=20)
    sub.add_parser('rules')
    p = sub.add_parser('gate'); p.add_argument('rule'); p.add_argument('source_file')
    p = sub.add_parser('author'); p.add_argument('rule'); p.add_argument('--name'); p.add_argument('--backend', default='auto')
    p = sub.add_parser('check', help='triage your own reaction')
    p.add_argument('guesses', nargs='*', help='TS guess .xyz files (one or many frames each), or one .json spec')
    p.add_argument('--smiles', help='atom-mapped reaction SMILES, every atom mapped (or a file containing it); optional: '
                                    'without it, bonds and stereocentres are read from the geometries (needs RDKit)')
    p.add_argument('--reactant'); p.add_argument('--product')
    p.add_argument('--charge', type=int, help='total charge (default: from the SMILES, or 0 without one)')
    p.add_argument('--multiplicity', type=int, help='spin multiplicity (default: from the SMILES, or 1 without one)')
    p.add_argument('--order', choices=['map', 'smiles'], default='map',
                   help="atoms listed by map number (default) or in SMILES order")
    p.add_argument('--reference', help='reference TS .xyz, to score the result (evaluation only)')
    p.add_argument('--write-xyz', help='write the recommended TS guess here')
    p.add_argument('--orca', help='write an ORCA OptTS+Freq input here (needs --write-xyz)')
    p.add_argument('--report', help='write a single-file HTML report card here')
    p = sub.add_parser('batch', help='triage a folder of reaction folders, or a CSV, into one verdict table')
    p.add_argument('source', help='a folder with one sub-folder per reaction, or a .csv (id, reactant, product, guesses)')
    p.add_argument('--out', default='tsso_batch', help='output folder (default: tsso_batch)')
    p.add_argument('--charge', type=int, default=0, help='total charge for reactions without a SMILES (default 0)')
    p.add_argument('--multiplicity', type=int, default=1, help='spin multiplicity for reactions without a SMILES (default 1)')
    p.add_argument('--reports', action='store_true', help='also write an HTML report card per reaction')
    p = sub.add_parser('plan', help='say where a fixed number of DFT runs should go')
    p.add_argument('source', nargs='?', default='', help='verdicts.csv from `tsso batch`, its folder, or a folder / CSV of '
                                                         'reactions; omit to use the RDB7 benchmark')
    p.add_argument('--budget', type=int, required=True, help='DFT runs you can afford')
    p.add_argument('--sample', type=int, help='benchmark: draw this many reactions at random')
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--evaluate', action='store_true', help='benchmark: show what the reference TS says about the picks')
    p.add_argument('--target', type=float, help='add certified trust at this average error rate (benchmark, or your own '
                                                'reactions with --calibration)')
    p.add_argument('--goal', choices=['find_errors', 'finish_ts'], default='find_errors',
                   help='find_errors: most disputed first (default). finish_ts: the runs most likely to end in a usable TS')
    p.add_argument('--audit', type=int, default=0, help='runs to spend on trusted reactions drawn at random; their '
                                                         'outcomes bound the error rate of the rest (see --results)')
    p.add_argument('--calibration', default='', help='your own reactions with known answers: a verdict table with a '
                                                      '"wrong" column, for --target')
    p.add_argument('--results', help='after the runs: a CSV with columns id,outcome (right or wrong); prints what they show')
    p = sub.add_parser('irc-check', help='does a reaction path (IRC) join this reactant to this product, with the right handedness?')
    p.add_argument('--reactant', required=True); p.add_argument('--product', required=True)
    p.add_argument('--forward', required=True, help='forward IRC branch (.xyz; the last frame of a trajectory is used)')
    p.add_argument('--backward', required=True, help='backward IRC branch')
    p.add_argument('--smiles', help='atom-mapped reaction SMILES (or a file with it); needed to check handedness')
    p.add_argument('--order', choices=['map', 'smiles'], default='map')
    p = sub.add_parser('agent', help='ask the planning agent a question (needs ANTHROPIC_API_KEY)')
    p.add_argument('question')
    p = sub.add_parser('evaluate', help='stereo-aware evaluation of any TS generator')
    p.add_argument('predictions'); p.add_argument('references'); p.add_argument('reactions')
    p.add_argument('--order', choices=['map', 'smiles'], default='map'); p.add_argument('--threshold', type=float, default=0.2)
    p = sub.add_parser('certify'); p.add_argument('--target', type=float, default=0.05)
    p.add_argument('--count', choices=['geometry', 'geometry_or_handedness'], default='geometry')
    p.add_argument('--seed', type=int, default=0)
    p = sub.add_parser('orca'); p.add_argument('reaction_id', type=int)
    sub.add_parser('summary')
    sub.add_parser('audit', help='where RDB7 SMILES and geometries disagree')
    sub.add_parser('mcp')
    p = sub.add_parser('mcp-config', help='print the settings that connect an agent app to the MCP server')
    p.add_argument('--client', choices=['claude-desktop', 'cursor', 'claude-code'], default='claude-desktop')
    p = sub.add_parser('skill', help='show or install the agent skill (SKILL.md) for Claude Code')
    p.add_argument('--install', action='store_true', help='copy it to ~/.claude/skills/ts-second-opinion/')
    p.add_argument('--project', action='store_true', help='with --install: copy it to ./.claude/skills/ instead')
    a = ap.parse_args(argv)
    if a.cmd == 'mcp':
        from .mcp_server import main as serve
        return serve()
    if a.cmd in ('mcp-config', 'skill'):
        from . import agents
        if a.cmd == 'mcp-config':
            print(agents.mcp_settings(a.client))
        elif a.install:
            print(f"installed the skill at {agents.install_skill('project' if a.project else 'user')}")
        else:
            print(agents.SKILL.read_text())
        return
    from . import service
    if a.cmd == 'triage':
        res = service.triage_reaction(a.reaction_id, a.score, a.report)
        _print(res, a.json)
        if not a.json and res.get('report'):
            print(f"  report card: {res['report']}")
    elif a.cmd == 'list':
        res = service.list_reactions(a.verdict, True if a.mirror_repaired else None, a.limit)
        if a.json:
            _print(res, True)
        else:
            print(f"{res['total']} reactions")
            for x in res['reactions']:
                print(f"  {x['reaction_id']:>6}  {ICON[x['verdict']]:<17} {'mirror-repaired' if x['mirror_repaired'] else ''}")
    elif a.cmd == 'rules':
        res = service.list_rules()
        if a.json:
            _print(res, True)
        else:
            for r in res['rules']:
                print(f"{'●' if r['used_in_triage'] else '○'} {r['name']}: {r['rule']}\n    {r['gate']}")
    elif a.cmd == 'gate':
        _print(service.gate_check(a.rule, Path(a.source_file).read_text()), True)
    elif a.cmd == 'author':
        from .author import author
        out = author(a.rule, a.name, a.backend)
        print('ACCEPTED -> ' + out.get('path', '') if out['accepted'] else 'REJECTED after all attempts')
    elif a.cmd == 'check':
        if len(a.guesses) == 1 and a.guesses[0].endswith('.json'):
            spec = json.loads(Path(a.guesses[0]).read_text())
            res = service.triage_structures(spec.get('mapped_reaction_smiles', ''), spec['reactant_xyz'], spec['product_xyz'],
                                            spec['guesses_xyz'], spec.get('order', 'map'), spec.get('charge'),
                                            spec.get('multiplicity'))
        else:
            if not (a.reactant and a.product and a.guesses):
                ap.error('check needs --reactant, --product and at least one guesses .xyz file (--smiles is optional)')
            smi = (Path(a.smiles).read_text().split()[0] if Path(a.smiles).is_file() else a.smiles) if a.smiles else None
            res = service.second_opinion(smi, Path(a.reactant), Path(a.product), [Path(g) for g in a.guesses],
                                         a.order, Path(a.reference) if a.reference else None, a.report,
                                         charge=a.charge, multiplicity=a.multiplicity)
        if 'error' not in res and a.write_xyz:
            Path(a.write_xyz).write_text(res['recommended_ts_xyz'] + '\n')
            if a.orca:
                from .triage import ORCA_TEMPLATE
                Path(a.orca).write_text(ORCA_TEMPLATE.format(rid='your reaction', source=f"verdict {res['verdict']}",
                                                             xyzname=Path(a.write_xyz).name,
                                                             charge=res['charge'], mult=res['multiplicity']))
        _print(res, a.json)
        if not a.json and 'error' not in res and a.write_xyz:
            print(f"  wrote {a.write_xyz}" + (f" and {a.orca}" if a.orca else ''))
        if not a.json and res.get('report'):
            print(f"  report card: {res['report']}")
    elif a.cmd == 'batch':
        from .batch import triage_batch
        res = triage_batch(a.source, a.out, a.charge, a.multiplicity, a.reports)
        if a.json or 'error' in res:
            _print(res, True)
        else:
            v = res['verdicts']
            print(f"{res['checked']} of {res['reactions']} reactions checked: {v['green']} trust, {v['amber']} check with DFT, "
                  f"{v['red']} re-generate" + (f"; {res['errors']} could not be checked" if res['errors'] else ''))
            for row in res['error_rows']:
                print(f"  ! {row['id']}: {row['error']}")
            print(f"  verdict table: {res['table']}")
            print('  ' + res['note'])
    elif a.cmd == 'plan':
        res = service.plan_dft_budget(a.budget, a.source, None, a.sample, a.seed, a.evaluate, a.target, None, a.goal,
                                      a.audit, a.calibration)
        if a.results and 'error' not in res:
            import csv as _csv
            from .plan import review_results
            got = {(r.get('id') or '').strip(): (r.get('outcome') or '').strip()
                   for r in _csv.DictReader(open(a.results, encoding='utf-8-sig')) if (r.get('id') or '').strip()}
            rev = review_results(res, got)
            if a.json or 'error' in rev:
                _print(rev, True)
            else:
                t = rev['targeted_runs']
                print(f"{rev['runs_reported']} runs reported. Targeted runs: {t['right']} right, {t['wrong']} wrong"
                      + (f" (re-generate: {', '.join(t['to_regenerate'])})" if t['to_regenerate'] else '') + '.')
                print('  ' + rev['trusted_reactions']['note'])
                if rev['runs_still_missing']:
                    print('  not reported yet: ' + ', '.join(rev['runs_still_missing']))
        elif a.json or 'error' in res:
            _print(res, True)
        else:
            from .plan import ACTION_LABEL
            print(res['in_plain_words'])
            for it in res['plan']:
                if it['action'] != 'trust':
                    print(f"  {ACTION_LABEL[it['action']]:<20} {it['id']:<14} {it['why']}")
            chk = res.get('reference_check')
            if chk:
                print(f"  reference check (evaluation only): {chk['run_dft']['geometry_wrong']} of {chk['run_dft']['reactions']} "
                      f"picks had a wrong geometry; picking at random would give "
                      f"{chk['expected_geometry_wrong_if_runs_were_picked_at_random']} on average")
            if res.get('plan_table'):
                print(f"  plan table: {res['plan_table']}")
            for c in res['caveats']:
                print('  note: ' + c)
    elif a.cmd == 'irc-check':
        smi = (Path(a.smiles).read_text().split()[0] if Path(a.smiles).is_file() else a.smiles) if a.smiles else ''
        res = service.irc_check(Path(a.reactant), Path(a.product), Path(a.forward), Path(a.backward), smi, a.order)
        if a.json or 'error' in res:
            _print(res, True)
        else:
            print(f"{'RIGHT' if res['outcome'] == 'right' else 'WRONG'}: {res['why']}.")
            for end in ('forward_end', 'backward_end'):
                if res.get(end, {}).get('bonds_that_differ'):
                    print(f"  {end.replace('_', ' ')}: nearest to the {res[end]['nearest']}, but differs at "
                          f"{', '.join(res[end]['bonds_that_differ'])}")
    elif a.cmd == 'agent':
        import os
        from .agent import run, http_sender, describe_numbers
        key = os.environ.get('ANTHROPIC_API_KEY')
        if not key:
            ap.error('tsso agent needs ANTHROPIC_API_KEY; `tsso plan` gives the same plan without a language model')
        try:
            out = run(a.question, http_sender(key))
        except RuntimeError as e:
            raise SystemExit(f'Could not ask Claude: {e}. `tsso plan` gives the same plan without it.')
        if a.json:
            _print(out, True)
        else:
            for st in out['steps']:
                print(f"  [tool] {st['tool']}({json.dumps(st['input'])})")
            print(out['answer'])
            print('  ' + describe_numbers(out))
    elif a.cmd == 'evaluate':
        res = service.evaluate_files(a.predictions, a.references, a.reactions, a.order, a.threshold)
        if a.json or 'error' in res:
            _print(res, True)
        else:
            t = res['threshold_A']
            print(f"{res['n']} reactions")
            print(f"  mean D-MAE                         {res['mean_dmae_A']:.3f} A")
            print(f"  mean RMSD, mirror allowed          {res['mean_rmsd_mirror_allowed_A']:.3f} A   (what ignore_chirality=True reports)")
            print(f"  mean RMSD, proper rotations only   {res['mean_rmsd_A']:.3f} A")
            print(f"  success (D-MAE <= {t} A)            {100 * res['success_dmae_only']:.1f}%")
            print(f"  correct handedness                 {100 * res['handedness_correct']:.1f}%")
            print(f"  success with correct handedness    {100 * res['success_dmae_and_handedness']:.1f}%")
            print(f"  wrong-handed but counted a success {100 * res['wrong_handed_counted_as_success']:.1f}%")
    elif a.cmd == 'certify':
        res = service.certify_trust(a.target, a.count, a.seed)
        if a.json or 'error' in res:
            _print(res, True)
        else:
            rep = res.get('over_2000_random_splits', {})
            print(f"Certified trust at a {100 * res['target_error_rate']:.0f}% target ({res['counting'].replace('_', ' ')} errors)")
            print(f"  calibrated on {res['calibration_reactions']} reactions; {res['trusted']} of {res['new_reactions']} new "
                  f"reactions trusted ({100 * res['share_trusted']:.0f}%)")
            print(f"  actual error rate among them in this one split (evaluation only): {100 * res['actual_error_rate_among_trusted']:.1f}%")
            if rep:
                print(f"  over 2,000 random splits: {100 * rep['mean_share_trusted']:.0f}% trusted, "
                      f"{100 * rep['mean_error_among_trusted']:.1f}% of them wrong on average")
            print('  ' + res['note'])
    elif a.cmd == 'orca':
        res = service.write_orca_input(a.reaction_id)
        _print(res if a.json else {k: v for k, v in res.items() if k != 'orca_input'}, True)
    elif a.cmd == 'audit':
        res = service.audit_rdb7(limit=10 if not a.json else 1000)
        if a.json:
            _print(res, True)
        else:
            print(f"{res['reactions_flagged']} of {res['reactions_checked']} RDB7 reactions have a structure whose bonding "
                  f"contradicts its atom-mapped SMILES{' (all in the product geometry)' if res['all_on_product_side'] else ''}.")
            print('  test-set reactions:', ', '.join(map(str, res['flagged_test_ids'])))
            for row in res['examples']:
                i = row['issues'][0]
                print(f"  {row['split']} {row['reaction_id']}: {i['side']} {i['atoms']} at {i['distance_A']:.2f} A: {i['kind']}")
    elif a.cmd == 'summary':
        _print(service.benchmark_summary()['headline'], True)


if __name__ == '__main__':
    main()

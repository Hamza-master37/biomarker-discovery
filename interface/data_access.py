"""Read coherent results and run the existing LangGraph, without changing agents."""
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STATE_PATH = ROOT / 'data/results/workflow_state.json'
STEPS = ['preprocessing', 'feature_selection', 'statistical_validation', 'report']


def read_state():
    if not STATE_PATH.exists():
        return {}
    return json.loads(STATE_PATH.read_text(encoding='utf-8-sig'))


def save_state(state):
    STATE_PATH.parent.mkdir(parents=True, exist_ok=True)
    temporary = STATE_PATH.with_suffix('.tmp')
    temporary.write_text(json.dumps(state, ensure_ascii=False, indent=2), encoding='utf-8')
    temporary.replace(STATE_PATH)


def execute(on_step):
    from workflow.biomarker_workflow import build_workflow

    state = {'project_root': str(ROOT), 'status': 'running',
             'completed_steps': [], 'results': {}, 'error': None}
    started = datetime.now(timezone.utc).isoformat()
    save_state({**state, 'started_at': started})
    try:
        for update in build_workflow().stream(state, stream_mode='updates'):
            for node, changes in update.items():
                state.update(changes)
                save_state({**state, 'started_at': started})
                on_step(node, state)
        if state['status'] != 'success' and state['status'] != 'error':
            raise RuntimeError('Le workflow ne s’est pas terminé correctement.')
    except Exception as exc:
        state.update(status='error', error=f'{type(exc).__name__}: {exc}')
    state.update(started_at=started, finished_at=datetime.now(timezone.utc).isoformat())
    save_state(state)
    return state


def load_results():
    state = read_state()
    if state.get('status') != 'success' or state.get('completed_steps') != STEPS:
        raise ValueError('Aucune exécution complète valide. Lancez l’analyse pour produire les résultats.')
    results = ROOT / 'data/results'
    processed = ROOT / 'data/processed'
    summary = json.loads((results / 'statistical_summary.json').read_text(encoding='utf-8-sig'))
    table = pd.read_csv(results / 'statistical_validation.csv')
    matrix = pd.read_csv(processed / 'protein_abundance_log2.csv', index_col='Sample')
    metadata = pd.read_csv(processed / 'sample_metadata.csv', index_col='Sample', dtype={'patient_id': str})
    report = (ROOT / 'reports/generated_reports/biomarker_report.md').read_text(encoding='utf-8')
    if not table['Uniprot ID'].is_unique or not metadata.index.is_unique or not matrix.index.is_unique:
        raise ValueError('Identifiants dupliqués dans les résultats.')
    if set(matrix.index) != set(metadata.index) or set(matrix.columns) != set(table['Uniprot ID']):
        raise ValueError('Les matrices et métadonnées ne correspondent pas.')
    if not np.isfinite(matrix.to_numpy(dtype=float)).all():
        raise ValueError('Valeurs non finies dans la matrice.')
    alpha = float(summary['alpha'])
    p = table[['p_value', 'p_adjusted_bh']].to_numpy(dtype=float)
    if not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError('P-values invalides.')
    table['significant_bh'] = table['p_adjusted_bh'] < alpha
    if (len(table) != summary['n_proteins_tested'] or
            int(table['significant_bh'].sum()) != summary['n_significant_bh'] or
            summary['n_patients'] != metadata['patient_id'].nunique()):
        raise ValueError('Résumé incompatible avec les résultats.')
    return state, summary, table, matrix, metadata.loc[matrix.index], report

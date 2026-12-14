"""Local research dashboard. Run from the project root with Streamlit."""
from pathlib import Path
from datetime import datetime, timezone
import sys
import threading

import numpy as np
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from interface import data_access as data

st.set_page_config(page_title='BioMarker Lab · Protéomique', page_icon=':material/biotech:', layout='wide')


@st.cache_resource
def execution_lock():
    return threading.Lock()


@st.cache_data(max_entries=2, show_spinner=False)
def cached_results(signature):
    return data.load_results()


LABELS = {
    'preprocessing': 'Prétraitement',
    'feature_selection': 'Sélection des features',
    'statistical_validation': 'Validation statistique',
    'report': 'Rédaction du rapport',
}

with st.sidebar:
    st.title('BioMarker Lab', icon=':material/biotech:')
    st.caption('PROTÉOMIQUE · IA AGENTIQUE')
    st.space('small')
    page = st.radio('Espace de travail', ['Vue d’ensemble', 'Protéines', 'Rapport', 'Méthode & données'], key='page')
    st.space('medium')
    st.badge('PXD008408', icon=':material/database:', color='green')
    st.markdown('**Cancer du sein**  \nTissus normaux et tumoraux appariés')
    st.caption('Projet académique · Hamza Chentouf\n\nMaster d’Excellence en IA · FS Ben M’Sik')
    st.link_button('Consulter l’étude', 'https://doi.org/10.3389/fmolb.2026.1739472', width='stretch')

header, action = st.columns([3, 1], vertical_alignment='bottom')
with header:
    st.caption('ESPACE DE RECHERCHE / DÉCOUVERTE DE BIOMARQUEURS')
    st.title('Des mesures aux résultats.')
    st.write('Explorez les signatures protéiques, suivez les quatre agents et documentez chaque résultat.')
with action:
    launch = st.button('Lancer l’analyse', icon=':material/play_arrow:', type='primary', width='stretch', key='launch')
    st.caption('Recalcule et remplace les résultats locaux.')

lock = execution_lock()
if launch:
    if not lock.acquire(blocking=False):
        st.warning('Une analyse est déjà en cours dans cette application. Réessayez après sa fin.')
        st.stop()
    try:
        with st.status('Analyse en cours…', expanded=True) as progress_status:
            progress = st.progress(0, text='Préparation des données')

            def on_step(node, state):
                if state['status'] == 'error':
                    st.error(state['error'])
                else:
                    st.write(f':material/check_circle: {LABELS[node]} — terminé')
                    progress.progress(len(state['completed_steps']) / 4, text=LABELS[node])

            final = data.execute(on_step)
            progress_status.update(
                label='Analyse terminée' if final['status'] == 'success' else 'Analyse interrompue',
                state='complete' if final['status'] == 'success' else 'error', expanded=False)
        cached_results.clear()
    except Exception as exc:
        st.error(f'Impossible de terminer l’analyse : {exc}')
        st.stop()
    finally:
        lock.release()

if lock.locked():
    st.info('Analyse en cours. Les résultats seront disponibles à la fin du calcul.')
    st.stop()

try:
    state = data.read_state()
    if state.get('status') == 'error':
        st.error(f"Dernière analyse interrompue : {state.get('error', 'Erreur inconnue')}")
        st.info('Les anciens résultats sont masqués. Corrigez la cause puis relancez l’analyse.')
        st.stop()
    if state.get('status') != 'success':
        st.info('Lancez une analyse complète pour afficher des résultats validés par le workflow. Une exécution interrompue doit être relancée.')
        st.stop()
    watched = [data.STATE_PATH, ROOT / 'data/results/statistical_summary.json',
               ROOT / 'data/results/statistical_validation.csv', ROOT / 'data/processed/protein_abundance_log2.csv',
               ROOT / 'data/processed/sample_metadata.csv', ROOT / 'reports/generated_reports/biomarker_report.md']
    signature = tuple((str(path), path.stat().st_mtime_ns, path.stat().st_size) for path in watched)
    state, summary, table, matrix, metadata, report = cached_results(signature)
except (OSError, ValueError, KeyError) as exc:
    st.error(f'Résultats indisponibles : {exc}')
    st.info('Vérifiez les fichiers sources puis utilisez « Lancer l’analyse ».')
    st.stop()

modified = datetime.fromtimestamp(data.STATE_PATH.stat().st_mtime, tz=timezone.utc)
st.caption(f'Dernier état enregistré : {modified:%d/%m/%Y à %H:%M} UTC · Workflow terminé · Données locales')

with st.container(horizontal=True):
    st.metric('Patients appariés', summary['n_patients'], border=True)
    st.metric('Échantillons', len(matrix), border=True)
    st.metric('Protéines analysées', len(table), border=True)
    st.metric('Significatives après BH', summary['n_significant_bh'], border=True,
              help=f"Seuil fixé à p ajustée BH < {summary['alpha']}. Ce n’est pas une validation clinique.")

alpha = summary['alpha']
if summary['n_significant_bh'] == 0:
    st.info(f"Aucune protéine ne franchit le seuil BH de {alpha}. Les tendances restent exploratoires ; cela ne démontre pas l’absence de différences biologiques.", icon=':material/info:')
else:
    st.info('Les protéines significatives sont des candidats exploratoires, sans validation clinique indépendante.')

if page == 'Vue d’ensemble':
    st.subheader('Un parcours, quatre agents')
    descriptions = ['Contrôler et agréger les mesures', 'Classer les différences appariées', 'Tester et corriger les 299 comparaisons', 'Documenter résultats et limites']
    for column, (step, label), description, number in zip(st.columns(4), LABELS.items(), descriptions, range(1, 5)):
        with column, st.container(border=True):
            st.caption(f'AGENT 0{number}')
            st.markdown(f'**{label}**')
            st.caption(description)
            st.badge('Terminé', color='green', icon=':material/check:')
    st.subheader('Amplitude et évidence statistique')
    st.caption('Chaque point représente une protéine. Axe horizontal : différence log2 moyenne BTUM − BTIS. Axe vertical : −log10 de la p ajustée BH.')
    plot = table[['Uniprot ID', 'mean_paired_log2_difference', 'p_adjusted_bh']].copy()
    plot['evidence'] = -np.log10(plot['p_adjusted_bh'].clip(lower=np.finfo(float).tiny))
    st.echarts_chart({
        'dataset': {'source': plot}, 'tooltip': {'trigger': 'item'},
        'grid': {'left': 65, 'right': 35, 'bottom': 65, 'top': 30},
        'xAxis': {'type': 'value', 'name': 'Différence log2 moyenne', 'nameLocation': 'middle', 'nameGap': 35},
        'yAxis': {'type': 'value', 'name': '−log10(p BH)'},
        'series': [{'type': 'scatter', 'symbolSize': 9,
                    'encode': {'x': 'mean_paired_log2_difference', 'y': 'evidence', 'tooltip': ['Uniprot ID', 'mean_paired_log2_difference', 'p_adjusted_bh']},
                    'markLine': {'symbol': 'none', 'data': [{'yAxis': float(-np.log10(alpha)), 'name': f'Seuil BH {alpha}'}],
                                 'label': {'formatter': '{b}'}}}]},
        height=390, key='evidence_plot', alt=f"Répartition des 299 protéines selon leur différence moyenne et leur p ajustée ; {summary['n_significant_bh']} franchissent le seuil BH.")
    left, right = st.columns(2)
    with left, st.container(border=True):
        st.markdown('**Avant correction**')
        st.metric('p brute < 0,05', summary['n_p_below_alpha_uncorrected'])
        st.caption('Un signal non corrigé ne suffit pas à déclarer une découverte.')
    with right, st.container(border=True):
        st.markdown('**Après correction**')
        st.metric('Plus petite p ajustée BH', f"{table['p_adjusted_bh'].min():.4f}")
        st.caption('La correction tient compte des 299 tests effectués.')

elif page == 'Protéines':
    st.subheader('Explorer les protéines')
    a, b = st.columns([2, 1])
    query = a.text_input('Rechercher un identifiant UniProt', placeholder='Ex. P07602', key='protein_query')
    only_significant = b.toggle('Significatives après BH uniquement', key='significant_only')
    filtered = table[table['Uniprot ID'].str.contains(query.strip(), case=False, regex=False)]
    if only_significant:
        filtered = filtered[filtered['significant_bh']]
    visible = ['Uniprot ID', 'median_paired_log2_difference', 'mean_paired_log2_difference', 'p_value', 'p_adjusted_bh', 'significant_bh']
    st.caption(f'{len(filtered)} protéine(s) affichée(s) / {len(table)} · Ordre : p ajustée puis p brute')
    if filtered.empty:
        st.info('Aucune protéine ne correspond aux filtres. Modifiez la recherche ou désactivez le filtre de significativité.')
    else:
        st.dataframe(filtered.sort_values(['p_adjusted_bh', 'p_value'])[visible], hide_index=True,
                     column_config={'median_paired_log2_difference': st.column_config.NumberColumn('Différence log2 médiane', format='%.3f'),
                                    'mean_paired_log2_difference': st.column_config.NumberColumn('Différence log2 moyenne', format='%.3f'),
                                    'p_value': st.column_config.NumberColumn('p brute', format='%.6f'),
                                    'p_adjusted_bh': st.column_config.NumberColumn('p ajustée BH', format='%.6f'),
                                    'significant_bh': st.column_config.CheckboxColumn('Significative BH')},
                     alt='Résultats filtrés par identifiant avec effets et p-values brutes et corrigées.')
        st.download_button('Exporter la sélection CSV', filtered.to_csv(index=False).encode('utf-8-sig'), 'proteines_selection.csv', 'text/csv', key='filtered_download')
        selected = st.selectbox('Protéine à examiner', filtered['Uniprot ID'].tolist(), key='selected_protein')
        detail = metadata[['patient_id', 'groupe']].copy()
        detail['abondance'] = matrix[selected]
        pairs = detail.pivot(index='patient_id', columns='groupe', values='abondance').sort_index(key=lambda idx: idx.astype(int))
        pairs.columns.name = None
        chart_data = pairs.reset_index()
        st.subheader(f'{selected} · Les 8 paires de tissus')
        st.echarts_chart({'dataset': {'source': chart_data}, 'legend': {}, 'tooltip': {'trigger': 'axis'},
            'xAxis': {'type': 'category', 'name': 'Patient'}, 'yAxis': {'type': 'value', 'name': 'Abondance log2'},
            'series': [{'type': 'bar', 'name': group, 'encode': {'x': 'patient_id', 'y': group}} for group in ['BTIS', 'BTUM']]},
            height=350, key='patient_plot', alt=f'Abondances log2 de {selected}, comparant les tissus BTIS et BTUM pour chacun des huit patients.')
        st.caption('BTIS : tissu normal · BTUM : tissu tumoral. Les valeurs sont déjà agrégées par échantillon ; les runs ne sont pas des patients indépendants.')
        st.subheader(f'{selected} · Comparaison par profil clinique')
        tumor = metadata.loc[metadata['groupe'].eq('BTUM')].set_index('patient_id')
        markers = tumor[['ER', 'PR', 'HER2']].fillna(' inconnu')
        profile = 'ER' + markers['ER'] + ' / PR' + markers['PR'] + ' / HER2' + markers['HER2']
        clinical = pairs.assign(Profil=profile, Différence=pairs['BTUM'] - pairs['BTIS'])
        clinical.index.name = 'Patient'
        st.dataframe(clinical[['Profil', 'BTIS', 'BTUM', 'Différence']],
                     alt=f'Profil tumoral et abondances log2 appariées de {selected} pour chaque patient.')
        summary_by_profile = clinical.groupby('Profil')['Différence'].agg(
            Patients='size', Médiane='median').reset_index()
        st.dataframe(summary_by_profile, hide_index=True,
                     column_config={'Médiane': st.column_config.NumberColumn('Différence médiane (log2)', format='%.2f')},
                     alt='Effectif et médiane des différences individuelles BTUM moins BTIS pour chaque profil.')
        st.caption('Une différence positive indique une abondance plus élevée dans la tumeur. '
                   'Les petits effectifs limitent cette comparaison à une description des profils observés.')

elif page == 'Rapport':
    st.subheader('Un rapport traçable, prêt à partager')
    x, y = st.columns(2)
    x.download_button('Télécharger le rapport Markdown', report, 'biomarker_report.md', 'text/markdown', icon=':material/download:', width='stretch')
    y.download_button('Télécharger les résultats complets', table.to_csv(index=False).encode('utf-8-sig'), 'statistical_validation.csv', 'text/csv', icon=':material/table_chart:', width='stretch')
    with st.container(border=True):
        st.markdown(report)

else:
    st.subheader('Comprendre le protocole')
    with st.container(border=True):
        st.markdown('**144 mesures → 48 blocs → 16 échantillons → 8 paires de patients**')
        st.write('Table S6 fournit les abondances aux sommes égales, compatibles avec TAS. Le pipeline calcule une médiane par bloc, puis par échantillon, avant la transformation log2.')
        st.write('Classement : amplitude de la médiane des différences appariées. Validation : test t apparié bilatéral et correction Benjamini–Hochberg sur toutes les protéines.')
        st.caption('Ce workflow déterministe orchestre quatre rôles spécialisés avec LangGraph. Il ne comporte pas de LLM ni de décision autonome.')
    st.subheader('Métadonnées cliniques')
    st.dataframe(metadata.reset_index(), hide_index=True, alt='Seize échantillons cliniques avec identifiant patient, groupe et annotations de Table S1.')
    st.subheader('Limites à garder visibles')
    st.markdown('- Cohorte de huit patients, sans validation indépendante.\n- Agrégation en deux étapes : choix du projet, à étudier par analyse de sensibilité.\n- Hypothèses du test t et dépendances entre protéines à examiner.\n- BH diffère de la correction par permutations de l’article.\n- Aucune performance diagnostique n’est mesurée.')
    st.caption('Sources locales : data/raw/BTIS-BTUM.xlsx et data/raw/data sheet 1.xlsx. L’application analyse ce dataset précis ; elle n’accepte pas de classeur arbitraire.')

st.space('small')
st.caption('BioMarker Lab · Projet 6 — Découverte de biomarqueurs en protéomique · Recherche exploratoire, sans usage diagnostique')

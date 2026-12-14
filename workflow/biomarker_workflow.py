from pathlib import Path
from typing import Any, TypedDict
import json

from langgraph.graph import StateGraph, START, END

from agents.preprocessing_agent import run_preprocessing
from agents.feature_selection_agent import run_feature_selection
from agents.statistical_validation_agent import run_statistical_validation
from agents.report_agent import run_report


PROJECT_ROOT = Path(__file__).resolve().parents[1]


class BiomarkerState(TypedDict):
    """Information shared between workflow nodes."""
    project_root: str
    status: str
    completed_steps: list[str]
    results: dict[str, Any]
    error: str | None


def execute_step(state, step_name, function, final_step=False):
    """Execute a module and return an update to the shared state."""
    print(f"\n[EN COURS] {step_name}", flush=True)

    try:
        result = function(project_root=Path(state["project_root"]))

        if result.get("status") != "success":
            raise RuntimeError(
                f"Statut inattendu : {result.get('status')}"
            )

    except Exception as exc:
        message = f"{step_name} — {type(exc).__name__}: {exc}"
        print(f"[ERREUR] {message}", flush=True)

        return {
            "status": "error",
            "error": message,
        }

    print(f"[OK] {step_name}", flush=True)

    return {
        "status": "success" if final_step else "running",
        "completed_steps": state["completed_steps"] + [step_name],
        "results": {
            **state["results"],
            step_name: result,
        },
        "error": None,
    }


def preprocessing_node(state: BiomarkerState):
    return execute_step(state, "preprocessing", run_preprocessing)


def selection_node(state: BiomarkerState):
    return execute_step(state, "feature_selection", run_feature_selection)


def validation_node(state: BiomarkerState):
    return execute_step(
        state,
        "statistical_validation",
        run_statistical_validation,
    )


def report_node(state: BiomarkerState):
    return execute_step(
        state,
        "report",
        run_report,
        final_step=True,
    )


def route_after_step(state: BiomarkerState):
    """Stop on failure; otherwise continue to the next module."""
    return "stop" if state["status"] == "error" else "continue"


def build_workflow():
    graph = StateGraph(BiomarkerState)

    graph.add_node("preprocessing", preprocessing_node)
    graph.add_node("feature_selection", selection_node)
    graph.add_node("statistical_validation", validation_node)
    graph.add_node("report", report_node)

    graph.add_edge(START, "preprocessing")

    graph.add_conditional_edges(
        "preprocessing",
        route_after_step,
        {"continue": "feature_selection", "stop": END},
    )
    graph.add_conditional_edges(
        "feature_selection",
        route_after_step,
        {"continue": "statistical_validation", "stop": END},
    )
    graph.add_conditional_edges(
        "statistical_validation",
        route_after_step,
        {"continue": "report", "stop": END},
    )

    graph.add_edge("report", END)

    return graph.compile()


def run_workflow(project_root=PROJECT_ROOT):
    project_root = Path(project_root).resolve()

    initial_state: BiomarkerState = {
        "project_root": str(project_root),
        "status": "running",
        "completed_steps": [],
        "results": {},
        "error": None,
    }

    workflow = build_workflow()
    final_state = workflow.invoke(initial_state)

    # Save the outcome of this execution, including module failures.
    results_dir = project_root / "data" / "results"
    results_dir.mkdir(parents=True, exist_ok=True)

    state_path = results_dir / "workflow_state.json"
    state_path.write_text(
        json.dumps(final_state, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    return final_state


if __name__ == "__main__":
    result = run_workflow()

    print("\n--- RÉSULTAT DU WORKFLOW ---")
    print(json.dumps(result, ensure_ascii=False, indent=2))

    if result["status"] != "success":
        raise SystemExit(1)
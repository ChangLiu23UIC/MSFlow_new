from __future__ import annotations

from enum import Enum
from typing import TYPE_CHECKING

from pydantic import BaseModel, model_validator

if TYPE_CHECKING:
    from agent.registry.skill_registry import SkillRegistry


class NodeStatus(str, Enum):
    PENDING = "pending"
    RUNNING = "running"
    COMPLETED = "completed"
    FAILED = "failed"


class NodeSpec(BaseModel):
    """Flat node definition for LLM tool input."""

    id: str
    skill: str
    title: str
    description: str
    parameters: dict[str, str] = {}


class EdgeSpec(BaseModel):
    """Edge definition for LLM tool input."""

    source: str
    target: str
    label: str | None = None


class WorkflowNodeConfig(BaseModel):
    """Parameter values assigned to this node's skill."""

    skill_name: str
    parameters: dict[str, str] = {}


class WorkflowNode(BaseModel):
    id: str
    title: str
    description: str
    status: NodeStatus = NodeStatus.PENDING
    config: WorkflowNodeConfig
    skill_ref: str  # references SkillDefinition.name


class WorkflowEdge(BaseModel):
    source: str  # node id
    target: str  # node id
    label: str | None = None  # e.g., "*.csv"


class Workflow(BaseModel):
    id: str
    title: str
    description: str
    nodes: list[WorkflowNode]
    edges: list[WorkflowEdge]

    @model_validator(mode="after")
    def _validate_structure(self) -> Workflow:
        node_ids = {n.id for n in self.nodes}

        for edge in self.edges:
            if edge.source not in node_ids:
                msg = f"Edge source '{edge.source}' not found in nodes"
                raise ValueError(msg)
            if edge.target not in node_ids:
                msg = f"Edge target '{edge.target}' not found in nodes"
                raise ValueError(msg)

        adjacency: dict[str, list[str]] = {nid: [] for nid in node_ids}
        for edge in self.edges:
            adjacency[edge.source].append(edge.target)

        visited: set[str] = set()
        rec_stack: set[str] = set()

        def has_cycle(nid: str) -> bool:
            visited.add(nid)
            rec_stack.add(nid)
            for neighbor in adjacency.get(nid, []):
                if neighbor not in visited:
                    if has_cycle(neighbor):
                        return True
                elif neighbor in rec_stack:
                    return True
            rec_stack.discard(nid)
            return False

        for nid in node_ids:
            if nid not in visited and has_cycle(nid):
                msg = "Workflow contains a cycle — must be a DAG"
                raise ValueError(msg)

        # Source / sink / hanging-node checks (skip for edge-less previews)
        if len(node_ids) > 1 and self.edges:
            in_degree = {nid: 0 for nid in node_ids}
            out_degree = {nid: 0 for nid in node_ids}
            for edge in self.edges:
                in_degree[edge.target] += 1
                out_degree[edge.source] += 1

            sources = {nid for nid, d in in_degree.items() if d == 0}
            sinks = {nid for nid, d in out_degree.items() if d == 0}
            hanging = {
                nid for nid in node_ids if in_degree[nid] == 0 and out_degree[nid] == 0
            }

            if not sources:
                msg = "Workflow must have at least one source node"
                raise ValueError(msg)
            if not sinks:
                msg = "Workflow must have at least one sink node"
                raise ValueError(msg)
            if hanging:
                labels = ", ".join(f"'{n}'" for n in sorted(hanging))
                msg = f"Hanging nodes with no edges: {labels}"
                raise ValueError(msg)

        return self

    def validate_skills(self, skill_registry: SkillRegistry) -> list[str]:
        """Validate skill references and required parameters. Returns error list."""
        errors: list[str] = []
        for node in self.nodes:
            skill = skill_registry.get(node.skill_ref)
            if not skill:
                errors.append(
                    f"Node '{node.id}' references unknown skill '{node.skill_ref}'"
                )
                continue
            for param in skill.parameters:
                if (
                    param.required
                    and param.name not in node.config.parameters
                    and param.default is None
                ):
                    errors.append(
                        f"Node '{node.id}' missing required "
                        f"parameter '{param.name}' "
                        f"for skill '{skill.name}'"
                    )
        return errors


class WorkflowPatch(BaseModel):
    """Partial update to an existing workflow."""

    updated_nodes: list[WorkflowNode] = []
    added_nodes: list[WorkflowNode] = []
    removed_node_ids: list[str] = []
    updated_edges: list[WorkflowEdge] = []
    added_edges: list[WorkflowEdge] = []
    removed_edges: list[dict] = []  # [{"source": "...", "target": "..."}]

from __future__ import annotations

import tempfile
from pathlib import Path
from typing import TYPE_CHECKING

import yaml

from agent.models.skill import SkillDefinition, SkillParameter

if TYPE_CHECKING:
    from storage.skill_storage import SkillStorageService


class SkillRegistry:
    def __init__(self, skills_dir: str | Path | None = None):
        self._skills: dict[str, SkillDefinition] = {}
        self._skills_version: str | None = None
        if skills_dir:
            self.load_from_directory(skills_dir)

    @property
    def skills_version(self) -> str | None:
        return self._skills_version

    def load_from_directory(self, skills_dir: str | Path) -> None:
        skills_path = Path(skills_dir)
        for skill_md in sorted(skills_path.glob("*/SKILL.md")):
            skill = self._parse_skill_md(skill_md)
            self._skills[skill.name] = skill

    def load_from_minio(self, skill_storage: SkillStorageService, version: str) -> None:
        """Download skills from MinIO and load into the registry."""
        tmp = tempfile.mkdtemp(prefix="msflow-skills-")
        skill_storage.download_version(version, Path(tmp))
        self.load_from_directory(tmp)
        self._skills_version = version

    def _parse_skill_md(self, path: Path) -> SkillDefinition:
        text = path.read_text(encoding="utf-8")

        # Parse YAML frontmatter between --- delimiters
        parts = text.split("---", 2)
        if len(parts) < 3:
            raise ValueError(f"Invalid SKILL.md format (missing frontmatter): {path}")
        frontmatter = parts[1]
        data = yaml.safe_load(frontmatter)

        parameters = []
        for param_data in data.get("parameters", []):
            parameters.append(SkillParameter(**param_data))

        scripts_dir = str(path.parent / "scripts")

        return SkillDefinition(
            name=data["name"],
            description=data["description"],
            inputs=data.get("inputs", []),
            outputs=data.get("outputs", []),
            parameters=parameters,
            scripts_dir=scripts_dir,
        )

    def get(self, name: str) -> SkillDefinition | None:
        return self._skills.get(name)

    def list_all(self) -> list[SkillDefinition]:
        return list(self._skills.values())

    def list_names(self) -> list[str]:
        return list(self._skills.keys())

    def to_prompt_description(self) -> str:
        """Format all skills for inclusion in agent system prompt."""
        lines = ["Available skills:\n"]
        for skill in self._skills.values():
            lines.append(f"## {skill.name}")
            lines.append(f"Description: {skill.description}")
            lines.append(f"Inputs: {', '.join(skill.inputs)}")
            lines.append(f"Outputs: {', '.join(skill.outputs)}")
            if skill.parameters:
                lines.append("Parameters:")
                for p in skill.parameters:
                    req = " (required)" if p.required else " (optional)"
                    default = f" [default: {p.default}]" if p.default else ""
                    if p.type == "enum" and p.values:
                        lines.append(
                            f"  - {p.name} ({p.type}: {', '.join(p.values)}): "
                            f"{p.description}{req}{default}"
                        )
                    else:
                        lines.append(
                            f"  - {p.name} ({p.type}): {p.description}{req}{default}"
                        )
            lines.append("")
        return "\n".join(lines)

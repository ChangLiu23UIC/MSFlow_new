import pytest

from agent.registry.skill_registry import SkillRegistry
from agent.registry.skill_source import load_skills

SKILL_MD = """---
name: proteomics-analysis
description: Analyse a quantitative proteomics matrix.
---

# proteomics-analysis
"""


@pytest.fixture
def skills_dir(tmp_path):
    d = tmp_path / "msskills" / "proteomics-analysis"
    d.mkdir(parents=True)
    (d / "SKILL.md").write_text(SKILL_MD, encoding="utf-8")
    return tmp_path / "msskills"


def test_a_local_directory_is_loaded_without_network_or_minio(skills_dir):
    registry = SkillRegistry()
    source = load_skills(registry, skill_storage=None,
                         skills_dir=str(skills_dir), version=None)
    assert source == f"local:{skills_dir}"
    assert registry.get("proteomics-analysis") is not None


def test_local_wins_over_github_so_offline_development_is_deterministic(skills_dir):
    def _explode(*a, **kw):
        raise AssertionError("GitHub must not be consulted when SKILLS_DIR is set")

    registry = SkillRegistry()
    load_skills(registry, skill_storage=None, skills_dir=str(skills_dir),
                version=None, sync=_explode)
    assert registry.list_all()


def test_an_empty_local_directory_raises_instead_of_serving_no_skills(tmp_path):
    registry = SkillRegistry()
    with pytest.raises(RuntimeError, match="no skills"):
        load_skills(registry, skill_storage=None,
                    skills_dir=str(tmp_path), version=None)


def test_a_failed_github_sync_raises_instead_of_booting_empty():
    def _fail(*a, **kw):
        raise OSError("network down")

    registry = SkillRegistry()
    with pytest.raises(RuntimeError, match="no skills"):
        load_skills(registry, skill_storage=object(), skills_dir=None,
                    version=None, sync=_fail)

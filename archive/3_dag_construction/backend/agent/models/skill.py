from pydantic import BaseModel, field_validator


class SkillParameter(BaseModel):
    name: str
    type: str  # "string" | "number" | "enum" | "boolean"
    description: str
    values: list[str] | None = None  # for enums
    default: str | None = None
    required: bool = False

    @field_validator("default", mode="before")
    @classmethod
    def coerce_default_to_str(cls, v: object) -> str | None:
        if v is None:
            return None
        return str(v)


class SkillDefinition(BaseModel):
    name: str
    description: str
    inputs: list[str]  # glob patterns: ["*.csv", "*.tsv"]
    outputs: list[str]  # glob patterns: ["*.csv"]
    parameters: list[SkillParameter] = []
    scripts_dir: str | None = None

import logging
import os
from contextlib import asynccontextmanager

from dotenv import load_dotenv
from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware

from agent.registry.skill_registry import SkillRegistry
from agent.registry.skill_source import load_skills
from agent.session.manager import SessionManager
from api.routes import configure, router
from db.engine import async_session_factory, init_db
from db.repository import SessionRepository
from storage.minio_client import StorageService
from storage.skill_storage import SkillStorageService

load_dotenv()

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# Initialize services (non-async)
storage = StorageService()
skill_storage = SkillStorageService()

model_name = os.getenv("MODEL_NAME", "openai:gpt-4o")
skill_registry = SkillRegistry()


@asynccontextmanager
async def lifespan(app: FastAPI):
    # Initialize database
    await init_db()
    logger.info("Database initialized")
    app.state.repo = SessionRepository(async_session_factory)
    app.state.session_manager = SessionManager(app.state.repo)

    try:
        storage.ensure_bucket()
        logger.info("MinIO sessions bucket ready")
    except Exception:
        logger.warning("MinIO not available — file uploads will fail")

    try:
        skill_storage.ensure_bucket()
        logger.info("MinIO skills bucket ready")
    except Exception:
        logger.warning("MinIO not available — skills storage will fail")

    # Skills: local directory wins, else GitHub release -> MinIO. Never silent —
    # an empty registry makes every add_node call fail as "unknown skill".
    skills_source = load_skills(
        skill_registry,
        skill_storage,
        skills_dir=os.getenv("SKILLS_DIR"),
        version=os.getenv("SKILLS_VERSION"),
    )
    logger.info(
        "Loaded %d skills (source %s)",
        len(skill_registry.list_all()),
        skills_source,
    )

    configure(skill_registry, model_name, storage, app.state.session_manager)
    yield


app = FastAPI(title="MSFlow API", version="0.1.0", lifespan=lifespan)

# CORS for frontend dev server
app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://localhost:5173", "http://localhost:3000"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# Register routes
app.include_router(router, prefix="/api")


@app.get("/health")
async def health():
    return {"status": "ok", "skills_loaded": len(skill_registry.list_all())}


if __name__ == "__main__":
    import uvicorn

    uvicorn.run("main:app", host="0.0.0.0", port=8000, reload=True)

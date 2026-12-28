"""HTTP service exposing a single trusted local model artifact."""
import os
from contextlib import asynccontextmanager
from pathlib import Path
import joblib
from fastapi import FastAPI,HTTPException
from pydantic import BaseModel,Field
from .model import predict

class MoleculeRequest(BaseModel):
    smiles: str=Field(min_length=1,max_length=2048)

def create_app(bundle_path=None):
    path=Path(bundle_path or os.environ.get("MOLTRIAGE_BUNDLE","models/bundle.joblib"))
    @asynccontextmanager
    async def lifespan(app):
        app.state.bundle=joblib.load(path)
        yield
    app=FastAPI(title="MolTriage",version="0.1.0",lifespan=lifespan)
    @app.get("/health")
    def health():
        b=app.state.bundle
        return {"ready":True,"dataset":b["dataset"],"model":b["model_name"],"schema_version":b["schema_version"]}
    @app.post("/predict")
    def inference(request:MoleculeRequest):
        try:
            return predict(app.state.bundle,request.smiles)
        except ValueError as exc:
            raise HTTPException(status_code=422,detail=str(exc)) from exc
    return app
app=create_app()

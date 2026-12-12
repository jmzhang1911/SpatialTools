"""Server-side data for each Dash browser session."""

from dataclasses import dataclass, field
from threading import Lock
from time import monotonic
from uuid import uuid4

from flask import g, request, session


@dataclass
class DashboardState:
    spatial: object
    initial_adata: object
    datasets: dict = field(default_factory=dict)
    uploads: dict = field(default_factory=dict)
    lock: Lock = field(default_factory=Lock, repr=False)
    touched: float = field(default_factory=monotonic)

    def dataset(self, name):
        return self.datasets.get(name) if name else self.initial_adata


def install_session_store(server, spatial, adata):
    states = {}
    states_lock = Lock()
    server.config.setdefault("SPATIALTOOLS_SESSION_TIMEOUT", 3600)

    @server.before_request
    def acquire_state():
        session_id = session.get("spatialtools_session")
        if session_id is None:
            session_id = session["spatialtools_session"] = uuid4().hex
        if not request.path.endswith("/_dash-update-component"):
            return

        now = monotonic()
        timeout = server.config["SPATIALTOOLS_SESSION_TIMEOUT"]
        with states_lock:
            for key, state in list(states.items()):
                if now - state.touched > timeout and not state.lock.locked():
                    del states[key]
            state = states.get(session_id)
            if state is None:
                state = states[session_id] = DashboardState(spatial, adata)
            state.touched = now
        state.lock.acquire()
        g.spatialtools_state = state

    @server.teardown_request
    def release_state(error=None):
        state = g.pop("spatialtools_state", None)
        if state is not None:
            state.touched = monotonic()
            state.lock.release()


def current_state():
    return g.spatialtools_state

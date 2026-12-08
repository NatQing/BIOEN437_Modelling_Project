class SimulationError(RuntimeError):
    """Raised when a simulation cannot continue (bad rate value, too many events, ...)."""

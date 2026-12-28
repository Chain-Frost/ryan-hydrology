from ryan_hydrology.functions.hydrology.event_frequency import aep_from_one_in_x

if aep_from_one_in_x(100) != 1.0:
    message = "Base API check failed"
    raise SystemExit(message)

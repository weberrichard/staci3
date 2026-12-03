# Development and confidential data

Development changes may be committed and pushed to the `dev` branch, as authorized by the repository owner. Keep `master` unchanged unless explicitly requested.

The real water networks are confidential. Keep their inputs and topology-bearing artifacts outside Git on whserver, under `/home/wr/iso_valves_data/` or the external run directories. Never publish real network files, matrices, node/edge lists, coordinates, or results containing their topology. Use synthetic fixtures for committed tests. Aggregate timing summaries may be discussed with the owner; raw real-network runs stay on whserver.

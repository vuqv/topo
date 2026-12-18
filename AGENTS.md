# Instructions for AI agents

## Setting up and running TOPO simulations

To prepare, run or analyse TOPO temperature-quench refolding simulations (from a protein structure
to a misfolding propensity), read and follow [`TOPO_SIMULATION_PROTOCOL.md`](TOPO_SIMULATION_PROTOCOL.md)
in this folder. It covers every stage: domain setup, nscale optimization, the 100-copy quench, the
mirror-image check, the Q and G order parameters, and the MSM. Its section 0 ("Rules for the agent")
applies throughout: plan first and wait for approval, fill in the site configuration (section 0.1)
with the user before starting, and do not submit jobs, delete files or commit without the user's
go-ahead.

Background on each topo feature is in `docs/usage/` (for example `domain_definition.rst`,
`stability_optimization.rst`, `mirror_detection.rst`) and the tutorials in `docs/tutorials/`.

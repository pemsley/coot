
# The MCP socket bridge is run as a subprocess (by claude, say), it is not imported,
# so it is installed in pkgdatadir/mcp/ (which is where src/vte.cc looks for it)
# not site-packages.
#
# The nobase_ prefix preserves the docs/skills/ directory layout: the bridge reads
# docs/skills/best-practices/SKILL.md relative to its own location.

cootmcpdir = $(pkgdatadir)/mcp

nobase_dist_cootmcp_DATA = \
   coot_mcp_socket_bridge.py              \
   docs/skills/NCS/SKILL.md               \
   docs/skills/best-practices/SKILL.md    \
   docs/skills/blobs/SKILL.md             \
   docs/skills/correlations/SKILL.md      \
   docs/skills/essential-api/SKILL.md     \
   docs/skills/figure-making/SKILL.md     \
   docs/skills/inline-graphs/SKILL.md     \
   docs/skills/model-building/SKILL.md    \
   docs/skills/pdbe-api/SKILL.md          \
   docs/skills/rdkit/SKILL.md             \
   docs/skills/refinement/SKILL.md        \
   docs/skills/validation/SKILL.md

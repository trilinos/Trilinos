# .agents/skills — Agent skill convention

Skills in this repo live under `.agents/skills/` (repo-level) or
`packages/<pkg>/.agents/skills/` (package-level). Each skill is a
directory containing a `SKILL.md` file with YAML front matter.

## Current skills

| Skill | Location |
|---|---|
| trilinos-release-notes | `.agents/skills/trilinos-release-notes/SKILL.md` |
| muelu-dev | `packages/muelu/.agents/skills/muelu-dev/SKILL.md` |

## Auto-discovery

Neither opencode nor Claude Code auto-scans `.agents/skills/`.
Directory symlinks bridge the gap:

- `.opencode/skills/<name>` → `.agents/skills/<name>` (opencode)
- `.claude/skills/<name>` → `.agents/skills/<name>` (Claude Code)

When adding a new skill, create it under `.agents/skills/` (or
the relevant package), then add a symlink in both `.opencode/skills/`
and `.claude/skills/`.

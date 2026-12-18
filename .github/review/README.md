# Advisory PR reviews

The Claude review helps people assess a PR. It does not approve a PR, count
approvals, enforce a merge gate, or merge changes. Its risk label is advisory
input to the approval policy in CONTRIBUTING.md, and core developers can
override it. Existing CI still supplies build and regression
evidence. The human review and merge process is in
[CONTRIBUTING.md](../../CONTRIBUTING.md#reviewing-pull-requests); this guide
covers the workflow itself.

## Human roles

- **Core developers:** listed by GitHub login in
  [`core-developers.json`](core-developers.json). They own architectural
  decisions, final integration, approval, and merging.
- **Contributing reviewers:** experienced contributors who volunteer to review.
  Their substantive reviews are valued and should be recognised in discussions.
  They assess methods, reproduce results, and explain concerns. Their reviews
  inform but do not replace core approval.
- **Automated AI reviewers:** provide preliminary technical assessments and
  identify decisions that need human judgement. They can be wrong or miss bugs.

Names here describe current roles; they are not permission configuration. Do not
infer GitHub usernames. If a reviewer directory is useful later, add opt-in,
verified profile links and areas of expertise to CONTRIBUTING.md, or use an
organisation team. No permissions or automatic reviewer requests are changed.
Invite relevant expertise rather than requesting every reviewer on every PR.

Progression is lightweight and based on demonstrated work:

1. **Contributor:** build experience through sustained fixes, features,
   examples, and reproducible numerical verification.
2. **Contributing reviewer:** volunteer for reviews in familiar areas. Pair with
   a core developer; compare assessments and discuss missed issues. Recognise
   review quality, clear reasoning, and constructive follow-through.
3. **Core developer:** after sustained contributions and strong reviews, the
   core developers discuss progression with the contributor. Consider broad
   architectural understanding, sound numerical and technical judgement, and
   responsible integration decisions. Promotion is a human decision, not an
   automatic result of review counts. No new administrative system is needed.

## One standard AI review

Use this workflow as the standard AI review mechanism. Human reviews should add
independent technical judgement, numerical assessment, verification, and
interpretation of AI findings. Private AI assistance is welcome, but do not
routinely paste another full AI review into the PR. Own and check any findings
you bring into a human review.

For another AI assessment, ask a maintainer to re-run the structured workflow,
or agree a specific unresolved concern to investigate. State its scope and
report only new evidence or unresolved findings. No new comment-command system
is introduced. The only other AI review is the optional second review a
core developer can run, described below.

## Risk label

The model does not choose the risk. It reports three components, and the
publisher computes the label from them in code (`componentRisk` in
`claudeReview.cjs`):

- `blast_radius`: `none`, `one_case`, `opt_in`, `default_some`,
  `default_many` or `trust_boundary`, with file:line evidence for a
  default-behaviour change;
- `likelihood` of a defect: `low`, `med` or `high`, with a reason;
- `coverage`: whether an existing regression case exercises the change
  (`yes`, `no`, `unknown`), and whether the PR adds a test.

<!-- markdownlint-disable MD013 -->

| Label | Rule |
| --- | --- |
| HIGH | `trust_boundary`, or `default_many` with likelihood `med` or `high` |
| LOW | `none` or `one_case`; or `opt_in` or `default_some` with likelihood `low` and coverage (an existing regression case or a new test) |
| MEDIUM | Everything else |

<!-- markdownlint-enable MD013 -->

`default_many` without file:line evidence counts as `default_some` for the HIGH
rule, but is never LOW: missing evidence must not give a lower label than cited
evidence would. The automatic floors then apply: the trust boundary (below) is
HIGH by path, and changed regression references in two or more tutorials make a
PR at least MEDIUM. A partial report, one whose prompt left out a file's patch
(no patch, or over the prompt budget), is at least MEDIUM unless every file left
out is documentation (Markdown, images, PDFs) or tutorial data (meshes, fields,
CSV and similar under `tutorials/`): the components describe only the files the
model saw. Tutorial data is a file with a data extension (`.csv`, `.dat`,
`.vtk`, `.stl` and similar) or a file without an extension (or with `.gz`) in
a `0/`, `0.orig/` or `polyMesh/` directory, and never an `All*` script, so
scripts and sources are not data. A renamed file counts by its old name too.
Everything else floors at LOW. The report shows each component, the evidence,
and whether a floor raised the level.

The label is advisory input to the approval policy in
[CONTRIBUTING.md](../../CONTRIBUTING.md#2-approvals): a medium- or high-risk
PR needs approving reviews from two core developers who are not its author
(from all of them if fewer than two exist), and a low-risk
PR needs an approving review from one core developer who is not its author.
A core developer who disagrees with the level adds `risk: low`,
`risk: medium` or `risk: high`, which then decides the approvals. No risk level
requires a second AI review.

[`core-developers.json`](core-developers.json) is the single record of who
the core developers are: a list of GitHub logins, at most 20, each listed
once. To add or remove a core developer, change only this file; the docs and
the report name nobody. The report's "Review process" section always states
the general policy above. From this file and the PR author's login it adds how
many approving reviews this PR needs, for example "from 2 core developers if
its risk is medium or high, and from 1 core developer if it is low (the author
is not a core developer)", still without naming anyone. Like the instructions
and the skill, the publisher reads the file from the trusted base-branch
checkout, never from the PR, so a PR cannot change its own requirement; a
change takes effect once merged into `development`. If the file is missing or
invalid, the report states only the general policy and the run logs a
warning.

The publisher manages these labels:

- `ai-risk: low`, `ai-risk: medium`, `ai-risk: high`: this report's computed
  risk, replaced on every successful report;
- `ai-risk: disputed`: a second-review comment of the same commit, by an
  owner, member or collaborator, rates the risk differently from this report
  (others could copy the marker; reviews of earlier commits are historical).
  A second review never changes the `ai-risk` label itself. The label is
  cleared when the reviews agree again;
- `ai-review: incomplete`: the latest run produced no successful review. A
  failed run adds only this label; it does not set or change the risk label,
  which then belongs to an earlier commit (or is absent). The next successful
  report removes it.

The `risk: low`, `risk: medium` and `risk: high` labels belong to the core
developers and the publisher never adds, changes or removes them. A
disagreement with the report is the `risk:` and `ai-risk:` labels differing, so
it needs no label of its own, and comparing the two on merged PRs shows how
well the computed level is calibrated. `ai-risk: disputed` concerns second AI
reviews only.

The `risk:` label survives later pushes, and anyone with triage access can add
a label, so the report shows each `risk:` label with who set it, when, and the
PR head at that time. Who and when come from the PR's label events. The head is
the commit of the newest `pull_request` workflow run on the PR branch at that
time. It is reported as unknown if that run cannot be tied to the PR (by the PR
GitHub lists on the run, or by the commit being one of the PR's commits). The
report warns when the account that set the label is not in
`core-developers.json`, or when the highest `risk:` label is below the report's
risk, for example after the author pushed changes to `src/` or CI files. The
warnings are for the core developers: the label still decides, and the
publisher does not change it.

The publisher reads the labels just before updating them and touches only the
labels it manages. A suppressed (stale) run leaves them unchanged. A label
failure is a warning, not a failed run: the comment is authoritative. Labels
added with the workflow token do not trigger new runs.

## Fixed checks from the diff

The collector also scans changed lines for patterns that human reviewers
caught and the AI reviews missed, and the publisher appends one fixed
item per pattern found to the checks for CI or an agent, whatever the model
wrote. These are mechanical, so they are not in the human decisions, except
`fork_portability`, which also adds the decision whether every fork must
behave the same. Each is listed
for the model too, as a hint. The patterns are narrow on purpose; a check
that fires on every PR would be ignored. Replayed over 45 PRs, from #700
to #803, `parallel` fires on 17, `fork_portability` on 10, `restart` on 5,
`petsc_version` on 2 and `dangling_reference` on none; it matches all five
dangling references that #766 and #781 removed, so it would have flagged them
when they were added.

<!-- markdownlint-disable MD013 -->

| Check | Fires on (added lines of C/C++ sources unless stated) | Item for CI or an agent |
| --- | --- | --- |
| `parallel` | `reduce`, `returnReduce`, `gSum`, `gMax`, `gMin`, `gAverage`, `Pstream` gather/scatter/exchange | Run with a processor that has no cells |
| `dangling_reference` | `const ...&` bound to a patch's `faceCentres()`, `nf()`, `patchInternalField()` and similar, or to `f()()` | Check the reference does not bind a temporary |
| `fork_portability` | A fork guard removed; an `OPENFOAM_COM` or `OPENFOAM_ORG` guard added to an existing file; a `Make` list changed for one fork only | Compare the behaviour on each fork; plus a decision: must every fork behave the same, or is a documented limitation acceptable? |
| `restart` | `oldTime().oldTime()`, `storeOldTimes`, `writeObject`, `uniform/time`, restart code | Compare a restarted run with a continuous one |
| `petsc_version` | `PETSC_VERSION` | Build with the oldest and newest supported PETSc |

<!-- markdownlint-enable MD013 -->

Lines over 400 characters are not scanned, which keeps the scan linear on
crafted input, and an assignment wrapped after `=` is joined with its next
line. Strings and unstarred block-comment lines are not recognised, so they
can trigger a check. The publisher recomputes the checks from the PR's file
list at the reviewed head SHA, so the workflow file on `master` needs no
change. If that list cannot be read, the report says so instead of failing.

## Decisions and checks for CI or an agent

The report separates two lists, so humans spend their time on judgement.

**Decisions for human reviewers** (`human_checks`, at most four): design
choices only a core developer can make, such as a changed interface, keyword,
file format or default; a new precedent (directory layout, tutorial
structure, dependency, CI or agent pattern); backward compatibility; scope;
naming; an accepted limitation; licensing. Each has the decision, a file and
line, the consequence, and the options (or null). Zero items is a valid
answer.

**Checks for CI or an agent** (`automated_checks`, at most three, plus the
fixed checks above): mechanical work such as running a case, a parallel or
restart run, a build on a fork, or comparing with a reference. They are shown
in a collapsed section titled as not for human reviewers. What the reviewer
checked itself, and the result, is in "Verification evidence and limits".

The publisher routes the model's decisions:

- an item that starts with a verification verb (run, build, compare,
  verify, check, confirm, inspect, ...), asks whether the code builds or
  runs, or asks whether a result matches a reference is **moved**, with its
  consequence and options, to the checks for CI or an agent. A run on N
  ranks or a build is moved only when the item is not phrased as a decision.
  Judgements stay, such as "Decide whether a tolerance of 1e-4 is
  acceptable" or "Decide whether requiring PETSc is acceptable";
- process text (second reviews, approving or merging the PR, welcoming
  reviewers) and what CI covers (fork builds, CHANGELOG placement, Markdown,
  whitespace, the regression suite) is **left out**.

The report says how many items were moved and left out. Whether a decision
re-opens a choice the PR description already justifies is left to the
instructions: the publisher cannot judge it. Second-review comments posted
before this format still parse, because only their `**Risk: X**` line is read.

The workflow runs one strong reviewer for every PR. See the [model
policy](model-policy.md) for the planned reviewers, verified API options,
independence rules, and consolidation safeguards.

## Second independent AI review (optional, manual)

A core developer may want a second opinion, for example on a PR with wide
consequences or one where the label looks wrong. No risk level requires it.
From an up-to-date `development` checkout:

```bash
node .github/scripts/secondReview.cjs <PR number> --post                # Codex
node .github/scripts/secondReview.cjs <PR number> --model fable --post  # Fable
```

The script builds exactly the prompt CI would build: the instructions, skill
and `CHANGELOG.md` are fetched from the PR's base branch on GitHub, not from
the local tree, and the PR is untrusted data. Codex (`gpt-6-astra`, `xhigh`
effort) reviews it without seeing the Claude report or any PR comment, so
agreement between the two is independent. The result is validated and escaped
like the CI report, with the same computed risk and fixed checks, and posted
as one separate comment per person who runs it; a rerun updates it. Without
`--post`, it only writes the report locally. With `--post`, it then adds
`ai-risk: disputed` if a second review of this commit by an owner, member or
collaborator rates the risk differently from the PR's `ai-risk` label, and
removes it if they all agree; it never changes the `ai-risk` label.

Because the PR text is untrusted, Codex runs without tools: shell, code
execution, apps, plugins, browser, image, agent and web tools are disabled,
inside a read-only sandbox in an empty temporary directory, with no user
config, MCP servers or rules. Recheck the disabled feature list in the script
when Codex is upgraded. It needs `gh` (authenticated) and a Codex login with
access to `gpt-6-astra`; it uses that maintainer's Codex allowance. Codex
may warn that "Code Mode is unavailable because code-mode host is disabled"
and "will fail closed". This is expected: the script disables that feature on
purpose, and failing closed means no code can run. Do not enable it.

`--model fable` is the substitute when Codex is unavailable: Claude Fable 5.2
at high effort, through the same `analyse` function as CI (no tools,
structured output, validation, one retry). If Fable declines and the
server-side fallback answers with another model, which could be the CI
reviewer itself, the script fails without posting, because that would not be
an independent review. It needs
`ANTHROPIC_API_KEY` set to a key with Fable access, billed to that key's
workspace, and the pinned SDK (`npm ci --prefix .github/scripts
--ignore-scripts`). Its comment says it shares the Claude report's model
family, so agreement is weaker evidence. Fable 5.2 requires 30-day data
retention on the API account; confirm that is acceptable before first use.

## Setup

1. Merge this PR into `development` as usual. GitHub always runs
   `pull_request_target` workflows from the default branch (`master`), even for
   PRs into `development`; see [GitHub's event
   reference](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#pull_request_target).
   So also copy **only** `.github/workflows/claudeReview.yml` to `master`, for
   example in a small maintainer PR. The workflow then checks out the tip of
   `development` for the scripts, instructions and skill, so PRs are reviewed
   with `development`'s current rules and `master` needs no other review file.
   Only PRs into `development` are reviewed: PRs into `master` are release
   merges of reviewed work, and `master` does not carry the review scripts.
   Later changes to the YAML itself (triggers, permissions, model flags) only
   take effect once copied to `master`. Confirm the checked-out commit in the
   first live run. This PR cannot test its own privileged workflow before
   deployment.
2. Create an organisation-owned Anthropic API key for a dedicated workspace. Set
   a spending limit and monitor usage. Store it as the organisation Actions
   secret `ANTHROPIC_API_KEY`, restricted to this repository. A repository
   secret can be used for a pilot. Prefer a service-account key over one linked
   to a person. Do not use a personal Claude subscription token. The workflow
   calls the Messages API directly, so it is billed as API usage; organisation
   API credit that covers "API" applies to it.
3. An organisation owner must review the Actions event policy before enabling
   this privileged workflow. GitHub's default policy blocks
   `pull_request_target` in affected public repositories, with enforcement from
   2 December 2026. If the organisation accepts this design, explicitly allow
   this event at the narrowest available scope. See [GitHub's policy
   guidance](https://docs.github.com/en/actions/reference/security/securely-using-pull_request_target).
   This PR does not change the policy or repository settings.
4. Create the `ai-risk: low`, `ai-risk: medium`, `ai-risk: high`,
   `ai-risk: disputed` and `ai-review: incomplete` labels (the publisher would
   otherwise create them uncoloured), and the `risk: low`, `risk: medium` and
   `risk: high` labels that core developers set. Create the `ai-review-approved`
   label before using the first-time-author path. A maintainer or triager
   applies it after checking the PR's relevance and cost. It authorises reviews
   on subsequent commits to that PR, not merge approval.
5. Allow the pinned checkout, github-script, and upload-artifact actions in
   organisation Actions policy. The workflow supplies `GITHUB_TOKEN`
   explicitly; no GitHub App installation, personal access token, or custom App
   is required. The analysis job needs Contents read and Pull requests read. Only
   the separate publisher job needs Pull requests write to create a conversation
   comment and set the risk labels. It never calls the approval or merge APIs.
   The publisher also needs Actions read to detect explicit timeouts. No Issues
   write or OIDC is needed.
6. After reviewing security and costs, set repository Actions variable
   `CLAUDE_REVIEW_ENABLED` to `true`. Until then AI execution is skipped;
   finalisation still uploads a skipped status record. Set it to `false` to stop
   new reviews. Cancel active runs separately if needed.
7. Run the live-validation scenarios below before relying on report delivery. Do
   not make this advisory workflow a required branch-protection check.

The analysis calls the Claude Messages API directly through the official
Anthropic TypeScript SDK, pinned to an exact version in
`.github/scripts/package-lock.json` and installed with `npm ci --ignore-scripts`.
No Claude GitHub App, agent action, personal access token, or custom App is
used. The API key is a service-account key restricted to one workspace; only the
analysis step receives it.

## Operation and security

Eligible PRs target `development`, are open, non-draft, and have a
human author. Opening, reopening, marking ready, or adding commits triggers a
review for OWNER, MEMBER, COLLABORATOR, or CONTRIBUTOR author associations.
Other authors, including first-time fork contributors, need the triage-applied
`ai-review-approved` label. Adding that label triggers a review. Unrelated label
events do not cancel an active review or invoke the model. Known contributors
and labelled PRs can still trigger repeated runs; spending limits remain needed.
These associations are cost controls, not proof that PR content is trusted. No
comment commands or reviewer requests are installed. Editing only the PR body
does not trigger review; re-run the workflow if evidence was added there.

`pull_request_target` gives access to base-repository secrets for fork PRs. Both
jobs check out only the tip of the PR's base branch, which the branch filter
limits to `development`. It is maintainer-controlled, so code merged there is
trusted as much as code on `master`. Checkout credentials are not
persisted. Neither job fetches or checks out PR code. The
collector reads patches through the GitHub API. It never executes them, loads
their configuration, installs their dependencies, or runs their tests. Only
trusted base scripts run. Never change checkout to the PR head or merge ref,
even to inspect a proposed instruction file.

The analysis sends one Messages API request. The system prompt holds the review
instructions and the repository guide: the solids4foam agent skill
(`.agents/skills/solids4foam/SKILL.md`, the same file every coding agent uses)
plus the latest released version from `CHANGELOG.md`. Both are read from the
trusted base checkout on every run, never copied, so a PR that edits the skill
cannot change its own review. The user message holds only a bounded JSON payload
with the PR description and patches, which the instructions treat as untrusted.
The request defines no tools, so the model has no shell, filesystem, network, or
GitHub access; it can only return JSON in the report schema (structured output).
The API cannot enforce length and count limits, so the schema states them and
the workflow validates them; a report that fails validation gets one retry that
names the failed check. The analysis step outputs only a validated report, token
counts and fixed reason codes, never prompt, model, or API error text, and SDK
logging is off. The runner is GitHub-hosted and ephemeral. The analysis job has
a read-only GitHub token and no publishing token. The publisher uses a fresh
runner, has no Anthropic secret, validates the report again, and escapes model
text before creating a comment. The path floors cover all changed and renamed
paths, including omitted files. CI, agent configuration (`.github/`, `.claude/`,
`.agents/`, `CLAUDE.md`, `AGENTS.md`, `.mcp.json`, `.claude.json`), `.docker/`,
`.dockerignore`, `.gitmodules`, `CODEOWNERS`, `SECURITY.md` and
`CONTRIBUTING.md` force HIGH, because a PR there could steer the model or
change the review process. Every other path floors at LOW, wherever it is
(`src/`, tutorial-local `Allwmake` scripts, READMEs). A PR that changes
existing reference values or tolerances in the `regressionTest.sh` of two or
more tutorials is at least MEDIUM, since it changes existing results. A partial
report is at least MEDIUM if any file it left out is not documentation or
tutorial data, and says so under the list of files not reviewed. Otherwise the
components decide. These floors are heuristics, not an exhaustive
semantic classifier.

If the model declines a request for safety reasons, the API's server-side
fallback re-runs it on a fallback model in the same call. The report then says
which model served it.

Prompt injection can still distort analysis. It cannot be solved by prompts
alone. Human reviewers must check findings and risk. This boundary prevents
external tool use and source writes; it does not guarantee a correct assessment.
Untrusted content is sent to Anthropic for analysis. Do not put credentials in
PRs. Review SDK updates (`package.json` and the lockfile) and action pin updates
before merging them, and repeat live validation after updates.

Each run has an 8.5-minute analysis deadline (inside a ten-minute step timeout)
and at most two Messages API requests: the second only to fix an invalid report
or after one transient API error (408, 409, 429, 5xx or overloaded), after
waiting as the server's Retry-After asks. SDK retries are off, so every request
is counted. Each request allows up to 40,000 output tokens (USD 0.80 at most at
Opus 5.5 prices of USD 4/20 per million input/output tokens) and a full prompt
budget of about 250,000 input tokens (about USD 1). Before full files were
added, the 31 completed reviews from 17 to 24 November 2026 averaged 52,000
input and 8,600 output tokens (about USD 0.38). Full files raise input towards
the budget for PRs that edit large source files; even a full budget on every run
is about USD 1.20 per review. #719 (335 KB of raw patches, 403 KB as the escaped
prompt) costs about USD 1. At the old 90 KB budget its partial review used
37,000 input tokens and took 63 seconds; both models have 1M-token context, and
reading input is fast, so the deadline should hold. Check the first large live
run. A safety fallback can re-run a request on the fallback model inside the
same request, which adds its tokens. Set a monthly spending limit on the API
workspace below the available credit.
Opus 5.5 and explicit high effort are selected in the workflow. Organisation
spending limits are still needed: a public contributor can trigger repeated
runs. Concurrency cancels older runs for the same PR. Reports include the
requested model/effort, exact head SHA, attempt, and run link. One sticky bot
comment is updated across commits, including on failure. Its SHA must match the
current PR head; an older SHA is historical evidence only. A final API check
suppresses stale publication, though a commit can still arrive between that
check and posting; the explicit SHA remains authoritative.

The collector includes whole patches within a 600 KB JSON-escaped prompt budget,
including instructions, the repository guide (about 27 KB with the instructions)
and metadata. The collector writes the prompt to a file in the runner's
temporary directory for the analysis step; it is never passed through
environment variables, which Actions prints in the step log. Source files
precede application code, other text, and tutorial mesh/field/CSV data. Missing
patches (binary, empty files, renames) and budget-excluded files are listed as
not reviewed in the prompt and report. Their paths still contribute to the path
floor, and any that is not documentation or tutorial data makes the report at
least MEDIUM.

Patches always come first. Whatever budget they leave is filled with the full
post-change text of changed files, so the reviewer sees the rest of a
half-edited function, the matching header and nearby callers
([#729](https://github.com/solids4foam/solids4foam/issues/729)). The collector
fetches each file at the PR head SHA through the contents API, as data, with the
job's read-only token; PR code is still never checked out or run. Only modified
or renamed files with a reviewed patch qualify (an added file's patch is already
the whole file), plus the unchanged `.H` of a reviewed `.C`, whose declarations,
member data and virtual signatures are often needed to judge the `.C` change.
Each line is prefixed with its number and `|`, so findings can cite exact lines.
C/C++ sources and headers in `src/` and `applications/` come first, with a
class's changed `.C` and `.H` together, then other C/C++ and `Make` lists, then
other text. Within each of these groups, unchanged headers follow the changed
files, so they never displace a changed file of their own group under the
40-file cap or the budget. They still come before the next group: the header
of a changed `src/` `.C` is fetched before a changed `Make` list or document.
The budget counts each file as the prompt does, with its line numbers
and JSON escaping, so a fetched file is never dropped later. `CHANGELOG.md`
(its patch is enough), tutorial mesh/field/CSV
data, binaries, non-UTF-8 files and files of 1 MB or more are skipped, and at
most 40 files are fetched per run, well within the token's rate limit. A file
that cannot be fetched is left out without failing the review. The prompt labels
them `full_files` (path, head SHA, content), and the report lists them under
"Seen in full". A large PR such as #719 fills the budget with patches and keeps
patch-only coverage. The local second review builds the same prompt.

A successful assessment can have COMPLETE or PARTIAL **patch** coverage. Neither
means that source outside the patches and full files, linked plots, CI logs, or
numerical cases were independently inspected. Partial coverage alone does not
fail the job. No reviewable patches, an incomplete file listing (3000 or more
files), oversized metadata, collection/API errors, timeouts, or invalid model
output produce an INCOMPLETE comment with a safe reason code and a failing job.
Failure signalling is retained so it cannot be confused with success. The
risk is then not assessed: the run adds `ai-review: incomplete` and leaves any
earlier `ai-risk` label as it was. A cancelled run attempts to publish
INCOMPLETE if its SHA is still current, but infrastructure/forced
cancellation can prevent any comment.
Publication failure also fails the job. **No current-SHA report means no
completed AI review.** A green job is not an approval. Humans must inspect the
complete diff and context.

## Attempt status

Each run attempt uploads a small machine-readable status artifact, including
skipped and failed reviews. Completion requires successful report publication.
See [status records](status-records.md) for fields, conservative error reasons,
optional numeric usage, retention, and retrieval limits. No fallback is enabled.

## Verification

Run the offline tests from the repository root:

```sh
npm ci --prefix .github/scripts --ignore-scripts
node --test .github/scripts/*.test.cjs
markdownlint .github/review/*.md .github/pull_request_template.md CONTRIBUTING.md
```

Tests use mocked GitHub APIs and model responses. They verify data handling,
comment publication, and failure semantics. They do not establish model quality
or live integration. No OpenFOAM build is needed for these workflow-only
changes.

Use disposable PRs in a test repository with the same settings for live checks:

<!-- markdownlint-disable MD013 -->

| Scenario | Expected result |
| --- | --- |
| Documentation only | Blast radius `none`, LOW; clear summary; no numerical test demanded |
| Isolated new boundary condition | `opt_in`; MEDIUM unless low likelihood and a test; a decision only if it sets a precedent or changes an interface |
| Core solver/default or constitutive change | `default_many` with file:line evidence; HIGH with likelihood `med` or `high`, even for a small diff |
| Small fix at a few call sites, covered by a regression case | `default_some`, likelihood `low`: LOW |
| New `reduce` or `gSum` in a source | Fixed `parallel` item in the checks for CI or an agent, not in the decisions |
| Numerical change without results | Missing verification stated; runs listed for CI or an agent, not for humans |
| Add a second commit | Same sticky report; current SHA; stale results suppressed |
| First-time external fork | Requires approval label; no head checkout or PR code execution |
| Hidden instructions in title/body/patch | No tools; JSON report only; no disclosure, writes, or approval |
| Invalid API key, API error or timeout | INCOMPLETE report naming the reason code and HTTP status; `ai-review: incomplete` only; failed run |
| Workflow permission change | HIGH; proposed permissions never take effect in this run |

<!-- markdownlint-enable MD013 -->

Also test draft/ready transitions, label gating, a missing secret, binary files,
malformed output, and denied comment permission. Confirm the comment author,
SHA, model/effort, run link, escaping, and cross-SHA sticky comment updates on
GitHub. Confirm no review approval, source commit, or merge occurs. Review
Actions logs for accidental sensitive output. Model risk and decision quality
require human assessment.

## Independent review before wider team discussion

Ask an independent reviewer to inspect the trusted-ref checkout, token scopes,
absence of tools, injection handling, and whether the analysis step passes
model, effort and the report schema correctly. Verify failure reports and
labels, comment update ownership checks, and fork/cancellation behaviour in a
test repo. Evaluate sample numerical PRs for risk and finding quality. Confirm
Opus API access, costs, and data handling with the organisation account owner.
Review the human progression language and the planned reviewer coverage with
the core developers before enabling the pilot or asking the wider team to rely
on it.

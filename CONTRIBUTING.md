---
sort: 2
---

# Contributing to solids4foam

Thank you for considering contributing to **solids4foam**!

Thanks for helping create a world where fluid and structure are solved using
your favourite CFD code.

By participating in this project, you agree to abide by our
[Code of Conduct](CODE_OF_CONDUCT.md).

## How Can I Contribute?

### 1. Reporting Bugs

If you encounter a bug, please open a
[GitHub issue](https://github.com/solids4foam/solids4foam/issues) and include
the following:

- A concise and descriptive title.

- Steps to reproduce the issue, along with explaining the expected behaviour.

- Relevant details, such as screenshots, logs, or error messages and an
  environment description in the following form:

  ```plaintext
  - OS version: Ubuntu 22.04.5 LTS
  - OpenFOAM version: openfoam2312
  - solids4foam version: 2.1
  - Docker image (if applicable)
  ```

### 2. Suggesting Features

We welcome ideas for new features! To suggest a feature:

- Open a [GitHub issue](https://github.com/solids4foam/solids4foam/issues) with
  the title: **Feature request: feature title**.
- Provide a detailed description of the proposed feature.
- Explain its potential benefits for the solids4foam toolbox.

### 3. Submitting Code Changes

#### Step 1: Fork and Clone

1. Fork the repository by clicking the "Fork" button on GitHub.

2. Clone your fork locally:

   ```bash
   git clone https://github.com/your-username/solids4foam.git
   cd solids4foam
   ```

#### Step 2: Make Your Changes

- Follow the
  [OpenFOAM Coding Style Guide](https://openfoam.org/dev/coding-style-guide/)).
- Ensure your code can be compiled and adheres to the existing code structure
  and organisation.
- Test your changes thoroughly with relevant test cases. Include or update
  tutorial cases if applicable.
- Document your code with clear comments. Comments describe the code as it
  is, not its history: do not refer to commit hashes, PR numbers or earlier
  versions of the code; that history belongs in git, the PR and
  `CHANGELOG.md`. This applies to case files and scripts too, such as
  `regressionTest.sh`. In case files and scripts only, an exception is
  allowed for a strong reason stated in the comment, such as pointing to the
  issue that documents a current limitation of the case.
- In a tutorial's `verification` directory, commit what a reader needs to
  repeat the study and understand its result: the scripts and case files, the
  reference data they need, and a `README.md` with the main results and
  conclusions, including the figures it shows. Do not commit execution logs,
  other generated output, dated, historical or superseded results, detailed
  research records or large datasets. Keep those with the paper or in a data
  repository.
- Describe user-facing changes under `[Unreleased]` in `CHANGELOG.md`. Put a
  new entry in the middle of its list, not at the top or the end, so that it
  does not conflict with the entries of other pull requests.
- Before submitting, check the code using available linters or style checkers
  ([shellcheck](https://www.shellcheck.net/#),
  [markdownlint](https://dlaa.me/markdownlint/)).

##### Code from other projects

If a file is based on code from OpenFOAM, foam-extend or another project, keep
the solids4foam header and add a `Based on` block to it. The block names the
original file and the version, and quotes the original copyright lines; see
`src/solids4FoamModels/numerics/AMIInterpolationS4F/AMIInterpolationS4F.C` for
an example. The licence of the code must be compatible with GPL-3.0-or-later.

CI checks the headers of changed `.C` and `.H` files with
`applications/scripts/solids4FoamChangeCopyright.sh`. Run on a file with the
OpenFOAM or foam-extend banner, the script replaces the header by the
solids4foam one. If that header holds a copyright notice, the script stops and
leaves the file as it is, and the header must be written by hand as above.

#### Step 3: Commit Your Changes

Write clear and descriptive commit messages and commit your changes. Reference
any related issues using hashtags if applicable::

```bash
git add file_name.C
git commit -m "Fix for issue #51"
```

#### Step 4: Push and Open a Pull Request

Push your branch to your fork:

```bash
git push
```

Go to the original solids4foam repository on GitHub and open a pull request
(target the `development` branch for your pull request). Include:

- **A clear title**, such as `Fix: Issue #123` or
  `Feature: Add new functionality`.
- **A detailed description** of your changes.
- Any **related issue numbers** (e.g., `Closes #123`).
- **Instructions or example cases** to test your contribution, if applicable.

## Reviewing Pull Requests

Every ready PR into `development` goes through the steps below. Core
developers approve and merge; they are listed by GitHub login in
[`.github/review/core-developers.json`](.github/review/core-developers.json).
Contributing reviewers are welcome on any PR.

### 1. Automated review and risk label

When a PR is marked ready, and on every later push, a Claude review is posted
as one comment and updated in place. It labels the PR `ai-risk: low`,
`ai-risk: medium` or `ai-risk: high`. A failed review adds only
`ai-review: incomplete` and leaves any earlier risk label as it was; re-run it
or review by hand. Check that the report's commit SHA matches the PR head
before relying on it. Iterate in draft to avoid a review on every push.

**First-time contributors:** the review runs automatically only for authors
who are owners, members, collaborators or previous contributors. For anyone
else nothing runs, and no comment appears, until a core developer adds the
`ai-review-approved` label. First check that the PR is relevant and contains
nothing suspicious, because the review sends its content to the API at our
cost. The label starts the review, and later pushes to that PR are reviewed
automatically. It authorises the review only, not a merge.

The model does not pick the risk. It reports how far the change reaches
(from no behaviour change, through one case and opt-in features, to default
behaviour of many cases, or CI and agent configuration), how likely a defect
is, and whether a regression case or new test covers it. The workflow
computes the label from those, and CI, agent configuration and this file are
HIGH by path. A PR that changes regression references in two or more tutorials
is at least MEDIUM. The [review guide](.github/review/README.md#risk-label)
gives the rules. The label is advisory input to the approval policy below.

**If you disagree with the level,** a core developer adds `risk: low`,
`risk: medium` or `risk: high`. That label decides the approvals, and the
automated review never changes it, so it survives later pushes. The report
shows who set it and at which commit, and warns if that person is not a core
developer or if the label is below the report's level, for example after later
pushes to `src/` or CI files: check that the label still holds before
approving. Do not edit the `ai-risk` labels by hand: the next push replaces
them. Where the two labels differ, they record a disagreement we can learn
from, so a short comment with the reason helps.

The report lists at most four **decisions for human reviewers**: design
choices only a core developer can make, such as a changed interface, keyword or
default, a new precedent or pattern for the codebase, backward compatibility,
scope, naming, an accepted limitation, or licensing. Each names the file and
line, why it matters and the options. Mechanical checks (run a case, build on
a fork, compare with a reference, confirm a value) are listed separately, in
a collapsed section **for CI or an agent**, not for human reviewers. That
section includes fixed checks the workflow adds when the diff matches known
pitfalls: collectives in parallel, references to temporaries, fork-specific
code, restart, and PETSc versions. Fork-specific code also adds a decision:
whether every fork must behave the same.

The reviews see every patch and, as far as the prompt budget allows, the full
post-change text of modified files, with C/C++ sources first. The report lists
which files were seen in full. Unchanged code is used only as context for the
changed lines; other files, such as callers elsewhere, are not seen. Human
reviewers and private agents with a full checkout cover that.

### 2. Approvals

- **Medium or high risk:** the PR needs approving reviews from two core
  developers who are not its author. If fewer than two core developers other
  than the author exist, it needs approving reviews from all of the other
  core developers.
- **Low risk:** the PR needs an approving review from one core developer who
  is not its author.

The level is the `risk:` label if a core developer has set one (the highest, if
there are several), and otherwise the `ai-risk` label. Core developers also
decide the level when the PR is labelled `ai-risk: disputed` or no report
assessed the risk. The reviewing core developers make the report's
decisions, and the author addresses findings before merge.

At every level you may check things privately with your own AI assistant. Do
not post another full AI review unless it adds something specific.

### 3. Optional second AI review

A core developer may run a second, independent AI review when they want
another opinion. No risk level requires it. The reviewer gets the same
instructions, patches and full files as the Claude report, but not the report
or any PR comment, so the two are independent. From an up-to-date
`development` checkout:

```bash
# Preferred: Codex (gpt-6-astra, xhigh), a different model family
node .github/scripts/secondReview.cjs <PR number> --post

# Substitute: Claude Fable 5.2 (high); needs ANTHROPIC_API_KEY and
# npm ci --prefix .github/scripts --ignore-scripts
node .github/scripts/secondReview.cjs <PR number> --model fable --post
```

Its risk is shown in its own comment and never changes the `ai-risk` label.
If it differs from the Claude report of the same commit, the PR is labelled
`ai-risk: disputed`;
look at both reports' components to see where they differ. Fable shares the
first report's model family, so agreement is weaker evidence. If Fable
declines and the API answers with another model, the script stops without
posting; use Codex. A report whose SHA no longer matches the PR head is
historical only.

### Contributing reviewers

You can check a numerical method, reproduce results, or explain a
compatibility concern. State what you inspected and what remains uncertain.
You may give your view on the report's decisions on any PR; core developers
still approve and merge.

Contributors develop into contributing reviewers through sustained work and
paired reviews. Progression to core developer depends on review quality,
architectural understanding, and sound technical judgement. Core developers
discuss that responsibility with the contributor; review counts do not grant
it.

The AI reviews are advisory. They can be wrong or miss bugs, and they never
replace human judgement or numerical verification. See the
[review guide](.github/review/README.md) for the workflow's security, costs
and setup.

## Questions?

If you have any questions or need assistance, we encourage you to use the
appropriate discussion platform based on your query:

- **User Support**: For general usage questions, user support, or
  troubleshooting, please post on the **CFD Online Forum**:
  [https://www.cfd-online.com/Forums/openfoam-cc-toolkits-fluid-structure-interaction/](https://www.cfd-online.com/Forums/openfoam-cc-toolkits-fluid-structure-interaction/)

- **Developer Discussions**: For discussions about development, contributions,
  or feature requests, please open a discussion on our **GitHub Discussions**
  page:
  <https://github.com/solids4foam/solids4foam/discussions>](<https://github.com/solids4foam/solids4foam/discussions>)

Thank you for contributing to solids4foam!

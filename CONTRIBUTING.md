# Contributing to sbx-smearer

## Commits, pull requests and issues

Commits and pull request titles follow [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/): `type(scope): summary`. Issue titles use the same form with three extra types.

| Type                        | Use it for                                         | Commits and PRs | Issues |
| --------------------------- | -------------------------------------------------- | --------------- | ------ |
| `feat`                      | something new that a user can see                  | yes             | yes    |
| `fix`                       | wrong behaviour or a wrong result                  | yes             | yes    |
| `docs`                      | documentation only                                 | yes             | yes    |
| `refactor`, `perf`, `style` | code changes that keep behaviour the same          | yes             | yes    |
| `test`, `build`, `ci`       | tests, dependencies and containers, GitHub Actions | yes             | yes    |
| `chore`                     | upkeep that fits nothing above                     | yes             | yes    |
| `revert`                    | undoing an earlier commit                          | yes             | no     |
| `experiment`                | a run, benchmark or evaluation to carry out        | no              | yes    |
| `question`                  | something to find out or decide                    | no              | yes    |
| `data`                      | notes on results, or a caveat for reading them     | no              | yes    |

- The scope is optional. It names the part of the repository, in lower case: a module (`cli`, `yc`, `smear`, `summary`), or an area such as `docker`, `deps`.
- The summary starts with a lower-case verb in the imperative (`add`, not `added` or `adds`) and has no full stop. Tool names keep their own case. Keep the line under 72 characters.
- An issue title says what should change or what is wrong. For `question` and `data`, a plain phrase is fine.
- A breaking change has `!` before the colon and a `BREAKING CHANGE:` footer that says what to do about it. What counts as breaking is set out under [Versions](#versions).
- A pull request takes the type of its most important change, and `!` if any of its commits has one. Branches are merged with a merge commit, so each commit on the branch needs a conventional message too.
- Close issues from the pull request body (`Closes #12`), not from its title.

```text
feat(cli): add -t N to run on several threads
fix(summary): refuse an input named OUT.summary.json
feat(cli)!: rename --lenient
experiment(smear): compare smeared reads with Demux 1.2
```

Issues and pull requests from before 2026-12-30 keep their old titles.

## Versions

Releases follow [Semantic Versioning 2.0.0](https://semver.org/spec/v2.0.0.html). The version describes the interface that other people and pipelines depend on: the command-line options, the smeared FASTQ, the keys in `OUT.summary.json`, the exit status, and the public items of the library.

| Change since the last release | From 1.0.0 | Before 1.0.0 |
| ----------------------------- | ---------- | ------------ |
| any commit with `!`           | major      | minor        |
| `feat`, and no `!`            | minor      | minor        |
| only `fix` or `perf`          | patch      | patch        |
| only other types              | no release | no release   |

A change to which bases get smeared is breaking, because the same input then gives different output.

To release:

1. On a branch, set `version` in `Cargo.toml` and run `cargo check` so that `Cargo.lock` follows.
2. Commit as `chore(release): <version>`, open a pull request and merge it.
3. In a second pull request, set both `SBX_SMEARER_REF` defaults in `Dockerfile` to a commit on `main` that has the new version, and update the `docker pull` line in the README. A commit can't hold its own hash, so this can't be part of step 2.
4. Tag the merge commit on `main` with the version, and make a GitHub release from the tag. Pushing the tag builds the image and publishes it to ghcr.io under the same version.

The tag is the bare version, `0.2.0` and not `v0.2.0`. The image has the same tag, which is what sbxmag pins.

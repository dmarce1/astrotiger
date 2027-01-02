# OctoII coordination policy

**Master owns the plan, assignments and integration. Each worker owns one
bounded assignment and its evidence.** Write an order before waking a worker.
Save repository changes at the end of every prompt. Integrate each verified
change as soon as it is ready, even while the larger experiment continues.

## Choose a model and effort for the work

Always use the **most advanced available version of the chosen model family**.
Check the available versions at setup and reassignment. Use the least expensive
model and effort that can reliably do the work. Record the exact version and
effort in the setup prompt and roster, then verify the chat settings. The
examples below describe roles, not permanent version pins.

| Work | Starting choice | OctoII example |
|---|---|---|
| Inventory, repeatable checks, concise summaries | Luna, low | Check test discovery, hashes and the integration matrix |
| Visual inspection | Terra, medium | Review plot labels, units and layout |
| Implementation and focused validation | Sol, medium | Implement a scoped change and test rollback |
| Difficult numerical reasoning or independent challenge | Astra, high | Distinguish a conservation defect from a rounding limit |
| Master decisions and cross-team review | Astra, Ultra | Resolve competing claims, scientific gates and integration order |

Give the harder model the smallest unresolved question. Return routine
implementation and verification to a less expensive worker. First check for a
missing file, tool, permission or test input. More reasoning cannot supply it.
Reuse existing evidence and keep idle checks short.

### When Max or Ultra is allowed

Master has standing approval for Astra Ultra. A **Luna, Terra or Sol** worker
may use a supported **Max or Ultra** setting without additional approval when
its expected total usage for comparable work is no greater than that of the
latest **Astra at Extra-High**. Equality qualifies. Record the basis for the
comparison in the assignment. This exception permits the higher effort when
useful. It does not make it the default.

Use the applicable [OpenAI credit rate card](https://help.openai.com/en/articles/12642688-chatgpt-rate-card-for-plus-pro-and-business)
and comparable task receipts or a conservative usage bound. Compare the same
scope, context, tools and speed. Count uncached input, cached input and output
separately, including billed reasoning. Sum tokens times each applicable
rate per million, divide by one million and include applicable tool charges.
Avoid double-counting cached input. A lower token rate alone cannot establish
a lower task total. [Reasoning effort can change usage](https://help.openai.com/en/articles/20001516-managing-usage-with-gpt-6-astra-in-chatgpt-and-codex).

If the comparison is unknown or exceeds the threshold, use an adequate lower
setting. If Max or Ultra is still necessary, ask the user with a clickable
choice first. The same approval requirement applies to Max or Ultra for any
other worker, including Astra and Claude. Never run duplicate expensive tasks
solely to justify an effort increase.

## Assign work that can proceed in parallel

1. Break the plan into independently testable changes. List prerequisites, the
   evidence that will decide each next step, and what must stop on failure.
2. Check ownership first. One implementation can own `main`. Give each
   additional implementation its own snake_case branch and worktree.
   Read-only reviews need no branch. Serialize competing edits to shared
   interfaces, build registration, checkpoint formats and constants. Never
   switch a dirty checkout or move another owner's edits.
3. Give each order a baseline, writable paths, inputs, comparison, acceptance
   criteria, resource budget, stop conditions and required evidence. Preserve
   pinned control revisions when branches move. Identify where a different
   scientific interpretation or compatibility change needs a user decision.
4. Let independent work proceed. Master resolves dependencies and promptly
   assigns released capacity to ready work. Workers cannot grant resources
   to peers. A reviewer can challenge an assumption without editing the
   implementation under review.

## Deliver once and recover safely

Keep a dedicated, local, Git-excluded `ocotII_handoff/chats/` directory.
Use one append-only JSON Lines pair per worker. Master alone writes
`NAME.from_master.jsonl`. The worker alone writes `NAME.to_master.jsonl`.
Use the separate inbox pair for the master review record. Keep rosters,
prompts, programs, logs and data outside the mailbox directory. Use the
handoff helper to check sequence numbers and references under brief locks.

| Step | Responsible party | Required action |
|---|---|---|
| Set up | Master | Verify identity, version, effort, scope, file pair and one fallback timer. Request readiness only. |
| Assign | Master | Write and verify a numbered `GO` or `QUESTION`. Reserve one wake for the exact worker and order under lock, release the lock, then wake the matching idle chat directly. |
| Pick up | Worker | Poll the file. Check the latest order, earlier receipts, running processes and artifacts. Record `STARTED` once before executing a current, unclaimed `GO`. |
| Report | Worker | Use the return file only. Record meaningful `PROGRESS`, `REVIEW`, `BLOCKED` or `DONE`. Use `DECISION REQUESTED` at the start of progress needing a decision. |
| Decide | Master | Check the evidence, update the progress app, issue the next bounded order or a reasoned hold, and acknowledge only the reviewed records. |

A direct wake asks the worker to poll. The order in the file controls scope.
Do not wake busy, unmatched, held or retired chats. Record delivery or
fallback once. Use the existing timer after failed or uncertain delivery.
Never duplicate the launch. After a restart, check for a surviving job and
recover its receipt before considering a retry. No direct worker replies or
peer dispatch. A delivery receipt or `ACK` alone does not establish progress.

## Schedule checks without overlapping work

- Master works continuously while decisions remain. After a clear final
  inbox scan, wait one minute without locks and check again. Use one master
  heartbeat. A new arrival during review is handled before waiting.
- Each worker has one 15-minute fallback check. For N workers, schedule
  worker i at the nearest second to `900 × i / N` after a UTC quarter hour,
  starting at zero and excluding master. Recalculate on roster changes.
  Update an existing timer in place. A `TIMER` receipt cannot claim work.
- Flag unclaimed orders or timer notices after 30 minutes and stale active
  reports after 45 minutes. Investigate before redispatching. Quiet checks
  create no work. `HOLD` retains the timer without reserving resources.
  `STOP` ends the assignment and retires that worker's timer. Retire the
  master heartbeat at plan completion or user cancellation.

## Protect scientific results and shared resources

Use MrCharlie first for CPU work and Sagan first for GPU work. Use the other
host for a capability or capacity gap. Keep matched comparisons on the same
hardware. Check actual availability, reserve only the resources needed, use
both sibling CPU locks and the applicable GPU lock, then verify job exit and
release. On Sagan put builds and compiler temporaries under `/var/tmp`.
Use the latest explicit War Thunder report. When on, all OctoII work on
Sagan together may use at most six physical cores and half the GPU.

Report the revision, private differences, machine, build settings, exact
checks, outcomes, exclusions, failures, job exits, evidence location and
released resources. Keep raw evidence on its authorized host. For performance
claims compare memory and instruction counts. For distributed work include
bytes and message counts. Preserve failing controls and never weaken a guard
to pass a test. Separate synthetic, single-host, distributed, restart and
physical claims. Stop at the boundary of the evidence.

## Save every prompt and merge continuously

Follow [Completing OctoII tasks](../AGENTS.md#completing-octoii-tasks).

1. **Before each reply that changes the repository**, inspect the diff and
   index. Stage only the owner's paths or hunks, including intended new files.
   Commit each coherent change and push the assigned branch normally. Verify
   local, tracking and GitHub tips. Label unfinished work and keep it on the
   feature branch. Report the commit, tests and limits. Never stage private
   handoffs, scratch, build output or unrelated edits. Skip empty commits.
2. **At every review**, identify the smallest change that can land safely.
   Reconcile it with current `main` and verify affected consumers and tests.
   A ready regression test can land while a proposed solver change is still
   under investigation. Record the exact outstanding check for deferred work.
3. **Serialize Git updates** with `/tmp/octoII_main_merge.lock`. Keep builds
   outside the lock. Recheck tips, ownership and the tested tree under lock.
   Merge into local `main`, immediately fast-forward the feature worktree to
   the merge commit and run `git push --atomic origin main <branch>`.
   Verify both local, tracking and live GitHub heads against that commit.
   Record the result before releasing the integration. If the tested inputs
   changed, reconcile and verify again. Never force-push.

## Report progress honestly

Count every worker once and exclude master. Show **working**, **waiting on
master** and **blocked** even at zero. Also account for queued, on hold,
overdue and finished workers. Count fresh starts and progress as work,
including analysis. Report actual machine usage separately if needed.
A dependency hold names its release condition. A blocker names the smallest
missing input or decision and who can supply it.

Update the approximate percent complete from verified milestones and their
weights. Preserve regressions, uncertainty and the next decision. A worker
wake, elapsed time or a branch push alone earns no scientific credit.

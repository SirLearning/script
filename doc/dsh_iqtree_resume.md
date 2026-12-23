# Resuming an IQ-TREE run under DSH without a PTY

## Symptom

Under DSH `workspace-write`, `screen -dmS` run from a private, writable run
directory can still exit 0 while creating no usable session. `strace` shows
`open("/dev/ptmx", O_RDWR) = -1 EACCES`, and Python `pty.openpty()` fails the
same way. The run directory is writable; only PTY allocation is denied.

Because the wrapper reports the screen command's exit status, verify the
session and its log exist rather than trusting `$?`.

## Confirmed non-PTY background probe

Starting a job with no PTY, detached from the call's lifetime, worked:

```bash
cd /abs/path/to/run/dir
nohup <command> < /dev/null > /abs/path/to/run/dir/iqtree.new.log 2>&1 &
echo $! > /abs/path/to/run/dir/iqtree.new.pid
disown
```

In the probe, the first tool call returned before the job finished and the work
completed normally about 20 seconds later. This is evidence for this setup
only: survival across a DSH restart or host reboot is **not verified**.

## Safely resuming one independent IQ-TREE run

Apply these steps only to a standalone IQ-TREE invocation, not to Nextflow.

1. **Check first, then back up.** Confirm the run directory, original command
   line, prefix, and any existing `CHECKPOINT` files. Copy the checkpoint set
   and existing logs to a timestamped backup directory before touching the run.
2. **Verify the previous process is gone, uniquely.** Match the exact process
   by its full command line and prefix, not by name alone, and confirm it has
   exited before starting another. Do not launch a second process against a
   prefix that is still being written.
3. **Reuse the original command and prefix.** Keep the same input alignment,
   model options, prefix, and output naming. Change only the thread count
   (for example `-T`). Do **not** add `--redo` or any flag that discards
   existing output.
4. **Never write the same prefix concurrently.** One prefix must be owned by
   exactly one live IQ-TREE process.
5. **Start with absolute paths from the run directory.** `cd` to the full run
   directory, use absolute paths for input, prefix, and the new log, and write
   to a fresh log file with a new PID file as shown above.
6. **Confirm progress from artifacts.** Verify the new PID is alive and
   advancing, and check the new log, `CHECKPOINT` updates, and output growth.
   Do not assume an old log line or old tree file came from the new process.
7. **Do not reuse or signal an old PID.** A stale PID file may now belong to an
   unrelated process; resolve the current process by its full command line
   before any signal.

## Nextflow is unchanged

This workaround applies only to independent programs. Real Nextflow pipeline
runs under `workflow/Genetics/` still follow `workstation-core`: start them in
a `screen` session from the conda `run` environment. Do not substitute `nohup`
for the Nextflow screen workflow.

## Sandbox boundary

The non-PTY probe ran inside the existing `workspace-write` policy; it did not
widen the sandbox, request PTY access, or escalate permissions.

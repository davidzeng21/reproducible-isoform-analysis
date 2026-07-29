# Platform locks

Platform locks are generated only after the corresponding environment has been
created and its key executables inspected on that platform.

Available:

- `workflow-driver-osx-arm64.txt` — exact explicit package/build lock for the
  verified Workflow Driver on macOS Apple Silicon.

Not yet available:

- Workflow Driver `linux-64` lock;
- rule-environment locks for either platform;
- DTU-environment locks for either platform.

Create the verified macOS driver from its explicit lock:

```bash
mamba create \
  --name isoform-workflow-driver \
  --file environments/locks/workflow-driver-osx-arm64.txt
```

Use the human-readable source definition when intentionally resolving updated
packages:

```bash
mamba env create -f environments/workflow-driver.yml
```

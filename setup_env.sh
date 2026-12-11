#!/usr/bin/env bash
# Re-creates the pinned Python environment. The Cowork VM does not keep pip installs between sessions,
# so run this at the start of any session that runs code:  bash setup_env.sh
set -e
python3 -m pip install --user -r "$(dirname "$0")/requirements.txt"
python3 -c "import sksurv, sklearn; print('sksurv', sksurv.__version__, '| sklearn', sklearn.__version__)"

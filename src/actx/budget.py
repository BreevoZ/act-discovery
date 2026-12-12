"""Quick ledger reconciliation. Use python -m actx.audit for a full content check."""
import json
from .audit import audit as verify


def audit():
    return verify(hashes=False)


if __name__=='__main__':
    print(json.dumps(audit(),indent=2,sort_keys=True))


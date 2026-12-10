# pDynamoWrapper test scripts

Test filenames retain the numeric identifier used by `ooccupy pDynamo --test N` and add a short underscore-separated description. Generated output directories deliberately retain the legacy `test_NN` names so existing artifacts and downstream path references remain valid.

Run one test through the stable numeric CLI:

```bash
ooccupy pDynamo --test 5
```

Or execute its descriptive script directly:

```bash
python Tests/pDynamoWrapper/test_05_relaxed_scan_1d.py
```

`Run_All.py` lists the primary scripts in numeric order. `test_13_nudged_elastic_band_with_logging.py` is a diagnostic variant and is intentionally excluded from that list.

Important dependency chains:

- Test 03 invokes tests 01 and 18 when their serialized systems are missing.
- Test 04 invokes test 03 when its optimized input is missing.
- Test 06 invokes test 05 when its one-dimensional scan inputs are missing.
- Tests 07–17 and 20–21 consume artifacts stored under the legacy `test_05`, `test_06`, and `test_08` output directories.

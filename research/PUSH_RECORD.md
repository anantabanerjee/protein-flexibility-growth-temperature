# GitHub's record of when commits reached the server

Retrieved 2026-12-04 from the GitHub repository activity API (`gh api repos/<owner>/<repo>/activity`). GitHub keeps this record for a limited time (about 90 days), so it is saved here. Raw response, minus account fields: `data/github_push_record.json`.

Each push moved the main branch from `before` to `after`; a commit is on the server no later than the push whose `after` it is (or is an ancestor of).

| Pushed (UTC) | From | To |
|---|---|---|
| 2026-12-02T03:14:51Z | 0000000 | 7057e9d |
| 2026-12-02T03:22:36Z | 7057e9d | 46446fe |
| 2026-12-02T03:30:28Z | 46446fe | 9b79b01 |
| 2026-12-02T04:07:11Z | 9b79b01 | 5e79a62 |
| 2026-12-02T04:13:44Z | 5e79a62 | ac339a5 |
| 2026-12-02T05:20:59Z | ac339a5 | 6f3971c |
| 2026-12-02T17:52:39Z | 6f3971c | 7ad7aee |
| 2026-12-02T22:11:37Z | 7ad7aee | 717be73 |
| 2026-12-02T22:18:27Z | 717be73 | 877bc23 |
| 2026-12-02T22:22:26Z | 877bc23 | 74f1a11 |
| 2026-12-02T22:24:03Z | 74f1a11 | 713061f |
| 2026-12-02T22:24:53Z | 713061f | b3f1635 |
| 2026-12-02T22:48:54Z | b3f1635 | 929a9b5 |
| 2026-12-03T00:15:15Z | 929a9b5 | 5f72e24 |
| 2026-12-03T00:15:24Z | 5f72e24 | d1866a5 |
| 2026-12-03T00:30:27Z | d1866a5 | 739fdb1 |
| 2026-12-03T01:11:11Z | 739fdb1 | 720589a |
| 2026-12-03T01:35:23Z | 720589a | 96f3596 |
| 2026-12-03T03:07:17Z | 96f3596 | e795070 |
| 2026-12-03T03:31:52Z | e795070 | fab1642 |
| 2026-12-03T08:40:17Z | fab1642 | 934ab70 |
| 2026-12-03T16:17:16Z | 934ab70 | 8d746bb |
| 2026-12-03T20:04:41Z | 8d746bb | c52226c |
| 2026-12-03T20:18:38Z | c52226c | 0d87a25 |
| 2026-12-04T05:29:30Z | 0d87a25 | 69359a8 |

## What this shows for paper 1

- The analysis plan (7ad7aee) reached GitHub at 17:52 UTC on 2 December 2026, 4 h 26 min before the confirmatory results (877bc23, pushed 22:18 UTC).
- Amendment 1 and the analysis code (717be73) reached GitHub at 22:11 UTC, 7 minutes before the results. The repository history alone cannot show that the run started after this push; the commit order does.
- Addendum A (74f1a11) reached GitHub at 22:22 UTC, before the tree script (713061f, 22:24) and the tree results (b3f1635, 22:48).
- The repository is private, so no outside party could see these pushes at the time. This record shows order, not independent witnessing.

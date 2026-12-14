# Exact original result files recovered from nested archives
The four files in this batch are original result text from the Full Savepoint (graph-frontier), Tensor Interface Frontier, Roots Orbit Frontier and Operator Order Frontier. Expected Git SHA-256 blob IDs were independently computed from the local archive members:
- archive/recovered/graph-frontier/cicada_operator_frontier_results.txt: 09c8cd7ce5369ab077cf061303b815faa5c92dc24a1893447eea2dba67044ab5
- archive/recovered/tensor-interface/contrast_results.txt: 85a25240e7deca000d24ccdcc5856c146820923101081832424842a13a8da830
- archive/recovered/roots-orbit/invariant_results.txt: f535d53fcfbb63af2885778c34979f95364a38e7fed4683e51ea02652d6f8408
- archive/recovered/operator-order/structured_results.txt: eb1e4eb0ae341dda4156189db8da7d8eec03cfe42c4eaa8dcf708e01c33feb0b
Verify against committed tree before claiming byte equality. These are historical numerical results, not new experiments or new plaintext. The graph operator sweep (9,821,952 candidates) and the roots grid test are negative; tensor contrast remains exploratory, with the exact frozen detail identity subsequently falsified by the anchor rectangle. The structured tag test is retrospective. Preserve the source archives and paired scripts.

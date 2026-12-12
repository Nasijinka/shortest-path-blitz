"""Shortest Path Blitz solver.

Reads the single case in the input directory (MAKEFUN_INPUT_DIR, else
/input) and writes answers to the output directory (MAKEFUN_OUTPUT_DIR,
else /output); standard input/output are not used.  The graph is
directed, nodes are 0-indexed, weights are integers in [0, 10**12] and
path totals can pass 2**53, so all arithmetic stays in Python ints.

Speed choices, for a fastest-wins grading over a few large cases and
some many-small-sources cases (reach is bounded, so reuse matters):

* one Dijkstra run per distinct query source, stopping as soon as every
  distinct target asked from that source has been settled;
* queries grouped source -> target -> indices, so repeated pairs are
  answered once;
* heap entries packed into single ints (distance << shift | node),
  which the C heap compares faster than (distance, node) tuples;
* a bytearray marking targets (1) and settled nodes (2), doubling as
  the stale-heap-entry check;
* fresh distance/state arrays when there are few sources (C-speed
  allocation), reused arrays reset via a touched list when there are
  many sources, so no O(N) clearing per source there;
* answers kept as ints and converted with map(str, ...) in C, unless
  queries repeat so much that converting each distinct answer once
  and sharing the string wins;
* when only a handful of distinct pairs is asked on a large graph,
  bidirectional Dijkstra per pair instead, which explores far less
  than a full run from each source.
"""

from os import environ, listdir

INF = 1 << 62


def _by_source(adj, groups, n, q, share_strings):
    from heapq import heappop as pop, heappush as push

    answers = ["-1"] * q if share_strings else [-1] * q
    shift = n.bit_length()
    mask = (1 << shift) - 1
    # Fresh arrays cost O(n) per source; touched-reset costs a check
    # per improvement.  Pick by how much fresh allocation would do.
    reuse = n * len(groups) > 262144
    if reuse:
        dist = [INF] * n
        state = bytearray(n)
        touched = []

    for source, by_target in groups.items():
        if not reuse:
            dist = [INF] * n
            state = bytearray(n)
        remaining = 0
        for target in by_target:
            if target != source:
                state[target] = 1
                remaining += 1
        if remaining:
            dist[source] = 0
            heap = [source]
            if reuse:
                touched.append(source)
                while heap:
                    key = pop(heap)
                    u = key & mask
                    mark = state[u]
                    if mark == 2:
                        continue
                    state[u] = 2
                    if mark:
                        remaining -= 1
                        if not remaining:
                            break
                    d = key >> shift
                    for v, w in adj[u]:
                        nd = d + w
                        if nd < dist[v]:
                            if dist[v] == INF:
                                touched.append(v)
                            dist[v] = nd
                            push(heap, (nd << shift) | v)
            else:
                while heap:
                    key = pop(heap)
                    u = key & mask
                    mark = state[u]
                    if mark == 2:
                        continue
                    state[u] = 2
                    if mark:
                        remaining -= 1
                        if not remaining:
                            break
                    d = key >> shift
                    for v, w in adj[u]:
                        nd = d + w
                        if nd < dist[v]:
                            dist[v] = nd
                            push(heap, (nd << shift) | v)
        if share_strings:
            for target, indices in by_target.items():
                if target == source:
                    text = "0"
                elif dist[target] != INF:
                    text = str(dist[target])
                else:
                    continue
                for idx in indices:
                    answers[idx] = text
        else:
            for target, indices in by_target.items():
                if target == source:
                    value = 0
                elif dist[target] != INF:
                    value = dist[target]
                else:
                    continue
                for idx in indices:
                    answers[idx] = value
        if reuse:
            for node in touched:
                dist[node] = INF
                state[node] = 0
            del touched[:]
            if remaining:  # unreached targets are still marked
                for target in by_target:
                    state[target] = 0
    return answers


def _bidirectional(adj, radj, groups, n, q, share_strings):
    """One bidirectional Dijkstra per distinct (source, target) pair.

    mu is the best complete s-t path seen so far, updated whenever a
    relaxation or a settled node meets the other side's distances;
    the search stops once the two heap tops sum to at least mu.
    """
    from heapq import heappop as pop, heappush as push

    answers = ["-1"] * q if share_strings else [-1] * q
    shift = n.bit_length()
    mask = (1 << shift) - 1
    dist_f = [INF] * n
    dist_b = [INF] * n
    touched_f = []
    touched_b = []

    for source, by_target in groups.items():
        for target, indices in by_target.items():
            if target == source:
                value = 0
            else:
                dist_f[source] = 0
                dist_b[target] = 0
                touched_f.append(source)
                touched_b.append(target)
                heap_f = [source]
                heap_b = [target]
                mu = INF
                while heap_f and heap_b:
                    while heap_f and (heap_f[0] >> shift) != dist_f[heap_f[0] & mask]:
                        pop(heap_f)
                    while heap_b and (heap_b[0] >> shift) != dist_b[heap_b[0] & mask]:
                        pop(heap_b)
                    if not heap_f or not heap_b:
                        break
                    if (heap_f[0] >> shift) + (heap_b[0] >> shift) >= mu:
                        break
                    if (heap_f[0] >> shift) <= (heap_b[0] >> shift):
                        key = pop(heap_f)
                        u = key & mask
                        d = key >> shift
                        other = dist_b[u]
                        if other != INF and d + other < mu:
                            mu = d + other
                        for v, w in adj[u]:
                            nd = d + w
                            if nd < dist_f[v]:
                                if dist_f[v] == INF:
                                    touched_f.append(v)
                                dist_f[v] = nd
                                push(heap_f, (nd << shift) | v)
                                other = dist_b[v]
                                if other != INF and nd + other < mu:
                                    mu = nd + other
                    else:
                        key = pop(heap_b)
                        u = key & mask
                        d = key >> shift
                        other = dist_f[u]
                        if other != INF and d + other < mu:
                            mu = d + other
                        for v, w in radj[u]:
                            nd = d + w
                            if nd < dist_b[v]:
                                if dist_b[v] == INF:
                                    touched_b.append(v)
                                dist_b[v] = nd
                                push(heap_b, (nd << shift) | v)
                                other = dist_f[v]
                                if other != INF and nd + other < mu:
                                    mu = nd + other
                value = mu if mu != INF else -1
                for node in touched_f:
                    dist_f[node] = INF
                for node in touched_b:
                    dist_b[node] = INF
                del touched_f[:]
                del touched_b[:]
            if share_strings:
                text = str(value)
                for idx in indices:
                    answers[idx] = text
            elif value != -1:
                for idx in indices:
                    answers[idx] = value
    return answers


def main():
    input_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(entry for entry in listdir(input_dir)
                if entry.endswith(".in"))
    with open(input_dir + "/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))

    n, m, q = nums[0], nums[1], nums[2]

    groups = {}
    queries = iter(nums[3 + 3 * m:])
    for idx, (s, t) in enumerate(zip(queries, queries)):
        groups.setdefault(s, {}).setdefault(t, []).append(idx)
    distinct = sum(len(by_target) for by_target in groups.values())
    share_strings = q > 2 * distinct
    # Bidirectional search pays only when very few pairs are asked on
    # a graph large enough that a per-source run explores much more.
    bidirectional = distinct <= 64 and m >= 200 * distinct

    adj = [[] for _ in range(n)]
    radj = [[] for _ in range(n)] if bidirectional else None
    edges = iter(nums[3:3 + 3 * m])
    if bidirectional:
        for u, v, w in zip(edges, edges, edges):
            if u != v:  # a self-loop never shortens a non-negative path
                adj[u].append((v, w))
                radj[v].append((u, w))
        answers = _bidirectional(adj, radj, groups, n, q, share_strings)
    else:
        for u, v, w in zip(edges, edges, edges):
            if u != v:
                adj[u].append((v, w))
        answers = _by_source(adj, groups, n, q, share_strings)

    if share_strings:
        out = "\n".join(answers) + "\n"
    else:
        out = "\n".join(map(str, answers)) + "\n"
    with open(output_dir + "/" + name[:-3] + ".out", "wb") as fh:
        fh.write(out.encode())


if __name__ == "__main__":
    main()

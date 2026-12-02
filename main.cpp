#include <algorithm>
#include <bit>
#include <chrono>
#include <climits>
#include <functional>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <vector>
using namespace std;

struct Interval {
    int l, r, w;
};

// map each interval's endpoint to 1-indexed ranks among the positions start-1, start, end, end+1
// O(n log n)
vector<Interval> compress(const vector<Interval>& intervals) {
    map<int, int> id;
    for (Interval iv : intervals) {
        id[iv.l - 1]; id[iv.l]; id[iv.r]; id[iv.r + 1];
    }
    int rank = 1;
    for (auto& entry : id) entry.second = rank++;

    vector<Interval> res;
    for (Interval iv : intervals) res.push_back({id[iv.l], id[iv.r], iv.w});
    return res;
}

// brute force in O(2^P n P), bit j-1 of mask means a stab at coordinate j
int stabBF(vector<Interval> intervals, int k) {
    int P = 0;  // max coordinate
    for (Interval iv : intervals) P = max(P, iv.r);

    int best = 0;
    for (unsigned int mask = 1; mask < (1u << P); mask++) {
        if (popcount(mask) > k) continue;

        int weight = 0;
        for (Interval iv : intervals) {
            bool stabbed = false;
            for (int j = 1; j <= P; j++) {
                if ((mask >> (j - 1)) & 1) {
                    if (iv.l <= j && j <= iv.r) { stabbed = true; break; }
                }
            }
            if (stabbed) weight += iv.w;
        }
        best = max(best, weight);
    }
    return best;
}

// gain[i][j]: weight of new intervals stabbed at j when previous stab is at i, i = 0 means no previous stab
// O(n^2)
vector<vector<int>> gainTable(const vector<Interval>& intervals, int P) {
    vector<vector<int>> gain(P + 1, vector<int>(P + 1, 0));
    for (int i = 0; i < P; i++) {
        vector<int> change(P + 2, 0);
        for (Interval iv : intervals) {
            if (iv.l <= i) continue;
            change[iv.l] += iv.w;
            change[iv.r + 1] -= iv.w;
        }
        int cum = 0;
        for (int j = i + 1; j <= P; j++) {
            cum += change[j];
            gain[i][j] = cum;
        }
    }
    return gain;
}

// dynamic programming in O(k n^2)
int stabK(vector<Interval> intervals, int k) {
    const int NEG = INT_MIN;
    int P = 0;  // max coordinate
    for (Interval iv : intervals) P = max(P, iv.r);
    vector<vector<int>> gain = gainTable(intervals, P);

    int K = min(k, P);
    // f[c][j]: max weight of stabbing c intervals with last stab at j
    vector<vector<int>> f(K + 1, vector<int>(P + 1, NEG));
    f[0][0] = 0;
    int best = 0;
    for (int c = 1; c <= K; c++) {
        for (int j = 1; j <= P; j++) {
            for (int i = 0; i < j; i++) {
                f[c][j] = max(f[c][j], f[c - 1][i] + gain[i][j]);
            }
            best = max(best, f[c][j]);
        }
    }
    return best;
}


// penalized unconstrained optimization in O(n^2)
// returns the best (value, stab count) with penalty lambda per stab, fewer stabs on ties
pair<int, int> penalizedStabSlow(const vector<vector<int>>& gain, int P, int lambda) {
    auto better = [](pair<int, int> a, pair<int, int> b) {
        return (a.first > b.first || (a.first == b.first && a.second < b.second)) ? a : b;
    };
    // best[j]: best result over stab sets whose last stab is at j, best[0] is the empty start
    vector<pair<int, int>> best(P + 1, {INT_MIN, 0});
    best[0] = {0, 0};
    pair<int, int> answer = {0, 0};
    for (int j = 1; j <= P; j++) {
        for (int i = 0; i < j; i++) {
            pair<int, int> cand = {best[i].first + gain[i][j] - lambda, best[i].second + 1};
            best[j] = better(best[j], cand);
        }
        answer = better(answer, best[j]);
    }
    return answer;
}

// max range tree (lazy propagation for range add and range max query)
struct MaxTree {
    using Val = pair<int, int>;  // (value, stab count)
    int size;  // range query on [0, size - 1]
    vector<Val> tree;  // implicit binary tree (root = tree[1])
    vector<int> lazy;  // lazy update to be applied to descendants

    MaxTree(int size) : size(size), tree(4 * size, {INT_MIN, 0}), lazy(4 * size, 0) {}

    static Val better(Val a, Val b) {
        return (a.first > b.first || (a.first == b.first && a.second < b.second)) ? a : b;
    }

    void apply(int node, int delta) {
        tree[node].first += delta;
        lazy[node] += delta;
    }

    void push(int node) {
        if (lazy[node] == 0) return;
        apply(2 * node, lazy[node]);
        apply(2 * node + 1, lazy[node]);
        lazy[node] = 0;
    }

    void add(int node, int lo, int hi, int l, int r, int delta) {
        if (r < lo || hi < l) return;
        if (l <= lo && hi <= r) { apply(node, delta); return; }
        push(node);
        int mid = lo + (hi - lo) / 2;
        add(2 * node, lo, mid, l, r, delta);
        add(2 * node + 1, mid + 1, hi, l, r, delta);
        tree[node] = better(tree[2 * node], tree[2 * node + 1]);
    }

    void assign(int node, int lo, int hi, int pos, Val value) {
        if (lo == hi) { tree[node] = value; return; }
        push(node);
        int mid = lo + (hi - lo) / 2;
        if (pos <= mid) assign(2 * node, lo, mid, pos, value);
        else assign(2 * node + 1, mid + 1, hi, pos, value);
        tree[node] = better(tree[2 * node], tree[2 * node + 1]);
    }

    Val query(int node, int lo, int hi, int l, int r) {
        if (r < lo || hi < l) return {INT_MIN, 0};
        if (l <= lo && hi <= r) return tree[node];
        push(node);
        int mid = lo + (hi - lo) / 2;
        return better(query(2 * node, lo, mid, l, r), 
                      query(2 * node + 1, mid + 1, hi, l, r));
    }

    void add(int l, int r, int delta) { add(1, 0, size - 1, l, r, delta); }
    void assign(int pos, Val value) { assign(1, 0, size - 1, pos, value); }
    Val query(int l, int r) { return query(1, 0, size - 1, l, r); }
};

// penalized unconstrained optimization in O(n log n)
// maintain a range tree of best[i] + gain[i][j] for max queries
pair<int, int> penalizedStabFast(const vector<Interval>& intervals, int P, int lambda) {
    vector<vector<Interval>> endsAt(P + 1);  // intervals ending at j
    vector<vector<Interval>> startsAt(P + 1);  // intervals starting at j
    for (Interval iv : intervals) {
        endsAt[iv.r].push_back(iv);
        startsAt[iv.l].push_back(iv);
    }

    MaxTree tree(P + 1);
    pair<int, int> answer = {0, 0};
    for (int j = 0; j <= P; j++) {
        // tree holds gain[i][j] + best[i] for i < j
        pair<int, int> cur = {0, 0};
        if (j > 0) {
            // query the best previous stab i < j
            auto [value, count] = tree.query(0, j - 1);
            cur = {value - lambda, count + 1};
            answer = MaxTree::better(answer, cur);
        }
        // add best[j] to the tree for future queries
        tree.assign(j, cur);
        if (j < P) {
            // remove intervals ending at j from the tree
            for (Interval iv : endsAt[j]) tree.add(0, iv.l - 1, -iv.w);
            // update the tree with intervals starting at j + 1
            for (Interval iv : startsAt[j + 1]) tree.add(0, j, iv.w);
        }
    }
    return answer;
}


int stabLagrange(vector<Interval> intervals, int k, bool optimized) {
    int P = 0;  // max coordinate
    for (Interval iv : intervals) P = max(P, iv.r);
    vector<vector<int>> gain;
    if (!optimized) gain = gainTable(intervals, P);
    
    int total = 0;
    for (Interval iv : intervals) total += iv.w;

    // lo - invalid, too many stabs, hi - valid, at most k stabs
    int lo = -1, hi = total + 1;
    pair<int, int> result;
    while (hi - lo > 1) {
        int mid = lo + (hi - lo) / 2;
        if (!optimized) result = penalizedStabSlow(gain, P, mid);
        else result = penalizedStabFast(intervals, P, mid);

        if (result.second <= k) hi = mid;
        else lo = mid;
    }
    int lambda = hi;
    if (!optimized) result = penalizedStabSlow(gain, P, lambda);
    else result = penalizedStabFast(intervals, P, lambda);

    auto [penalizedUsed, used] = result;
    int penalizedK = penalizedUsed;  // marginal penalized gains (from used to k) are 0
    return penalizedK + lambda * k;  // remove the stab penalties
}


// Lagrangian optimization in O(n^2 log nw), binary search on the stab penalty
int stabLagrangeSlow(vector<Interval> intervals, int k) {
    return stabLagrange(intervals, k, false);
}

// Lagrangian optimization using penalizedStabFast without explicit gain table
// O(n log n log nw)
int stabLagrangeFast(vector<Interval> intervals, int k) {
    return stabLagrange(intervals, k, true);
}

// random intervals with 1 <= l <= r <= maxCoord and 1 <= w <= maxW
vector<Interval> randomIntervals(int n, int maxCoord, int maxW, unsigned seed) {
    mt19937 rng(seed);
    uniform_int_distribution<int> coord(1, maxCoord), weight(1, maxW);
    vector<Interval> intervals(n);
    for (Interval& iv : intervals) {
        iv.l = coord(rng);
        iv.r = coord(rng);
        if (iv.l > iv.r) swap(iv.l, iv.r);
        iv.w = weight(rng);
    }
    return intervals;
}

bool validate() {
    const int TRIALS = 100000;
    const unsigned SEED = 42;
    mt19937 rng(SEED);

    auto solvers = vector{
        //pair{"brute force", &stabBF},
        pair{"dp", &stabK},
        pair{"lagrange", &stabLagrangeSlow},
        pair{"lagrange fast", &stabLagrangeFast},
    };

    for (int trial = 1; trial <= TRIALS; trial++) {
        if (trial % 1000 == 0) cout << "trial " << trial << "\n";
        int n = uniform_int_distribution<int>(6, 15)(rng);
        vector<Interval> intervals = randomIntervals(n, 30, 10, SEED + trial);
        vector<Interval> compressed = compress(intervals);

        for (int k = 1; k <= n; k++) {
            vector<int> results;
            for (const auto& [name, solve] : solvers) results.push_back(solve(compressed, k));

            for (size_t s = 1; s < solvers.size(); s++) {
                if (results[s] == results[0]) continue;
                cout << "mismatch on trial " << trial << ": n = " << n << ", k = " << k << "\n";
                for (size_t t = 0; t < solvers.size(); t++) {
                    cout << solvers[t].first << " = " << results[t] << "\n";
                }
                for (Interval iv : intervals) {
                    cout << iv.l << " " << iv.r << " " << iv.w << "\n";
                }
                return false;
            }
        }
    }

    cout << TRIALS << " random trials, all agree\n";
    return true;
}

// time each solver on a random compressed example
void benchmark(int n, int k, int maxCoord, int maxW) {
    auto solvers = vector{
        //pair{"brute force", &stabBF},
        //pair{"dp", &stabK},
        pair{"lagrange", &stabLagrangeSlow},
        pair{"lagrange fast", &stabLagrangeFast},
    };
    vector<Interval> sample = compress(randomIntervals(n, maxCoord, maxW, 42));
    vector<int> results;
    for (const auto& [name, solve] : solvers) {
        auto start = chrono::system_clock::now();
        int r = solve(sample, k);
        auto elapsed = chrono::system_clock::now() - start;
        results.push_back(r);
        cout << name << ": " << chrono::duration<double>(elapsed).count() << " ms\n";
    }
    for (int s = 1; s < solvers.size(); s++) {
        if (results[s] != results[0]) {
            cout << "mismatch: " << solvers[s].first << " = " << results[s] << ", " << solvers[0].first << " = " << results[0] << "\n";
        }
    }
}

int main() {
    //validate();
    benchmark(3000, 300, 100000, 1000);
    return 0;
}

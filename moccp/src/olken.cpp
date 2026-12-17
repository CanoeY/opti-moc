#include <bits/stdc++.h>
#include <ext/pb_ds/assoc_container.hpp>
#include <ext/pb_ds/tree_policy.hpp>

using namespace std;
using namespace __gnu_pbds;

// Order-statistics tree (red-black tree) keyed by timestamp
using OST = tree<long long, null_type, less<long long>, rb_tree_tag, tree_order_statistics_node_update>;

class OlkenReuseDistance {
public:
    OlkenReuseDistance() : current_time(0) {}

    // Process a single access 'key' and return its reuse distance (or -1 for cold miss)
    long long access(long long key) {
        current_time++;
        auto it = last_time.find(key);
        if (it == last_time.end()) {
            // cold start
            last_time[key] = current_time;
            ost.insert(current_time);
            return -1;
        }
        long long old_ts = it->second;
        // number of newer accesses = total size - order_of_key(old_ts) - 1
        long long idx = ost.order_of_key(old_ts);
        long long size = ost.size();
        long long reuse_dist = size - idx - 1;

        // update structures: remove old timestamp, insert new
        ost.erase(old_ts);
        ost.insert(current_time);
        it->second = current_time;

        return reuse_dist;
    }

private:
    OST ost;
    unordered_map<long long, long long> last_time;
    long long current_time;
};

// Compute reuse distances for a sequence
vector<long long> computeReuseDistances(const vector<long long>& seq) {
    OlkenReuseDistance rd;
    vector<long long> distances;
    distances.reserve(seq.size());
    for (auto key : seq) {
        distances.push_back(rd.access(key));
    }
    return distances;
}

int main() {
    vector<vector<long long>> tests = {
        {1, 2, 1, 3, 2},
        {4, 5, 6},
        {3, 3, 3, 3},
        {1, 2, 3, 4, 2, 1, 5, 3, 2}
    };
    vector<string> descriptions = {
        "Sequence [1,2,1,3,2]",
        "Sequence [4,5,6]",
        "Sequence [3,3,3,3]",
        "Sequence [1,2,3,4,2,1,5,3,2]"
    };
    vector<string> expected = {
        "-1 -1 1 -1 2",
        "-1 -1 -1",
        "-1 0 0 0",
        "-1 -1 -1 -1 2 3 -1 4 3"
    };

    for (size_t i = 0; i < tests.size(); ++i) {
        auto res = computeReuseDistances(tests[i]);
        cout << descriptions[i] << ":\n";
        for (auto d : res) {
            if (d < 0) cout << "-1 ";
            else cout << d << " ";
        }
        cout << "\nExpected: " << expected[i] << "\n\n";
    }
    return 0;
}

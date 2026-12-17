#include <vector>
#include <unordered_map>
#include <iostream>
#include <algorithm>

// 树状数组（Fenwick Tree）用于高效区间查询
class Fenw {
    std::vector<int> tree;
    int n;
public:
    Fenw(int size) : n(size), tree(size + 1, 0) {}

    // 更新操作：在index位置增加delta
    void update(int index, int delta) {
        while (index <= n) {
            tree[index] += delta;
            index += index & -index;  // 移动到父节点
        }
    }

    // 查询前缀和：[1, index]
    int query(int index) {
        if (index < 1) return 0;
        if (index > n) index = n;
        int s = 0;
        while (index > 0) {
            s += tree[index];
            index -= index & -index;  // 移动到前一个节点
        }
        return s;
    }

    // 区间查询：[l, r]
    int query(int l, int r) {
        if (l > r) return 0;
        return query(r) - query(l - 1);
    }
};

std::vector<int> computeReuseDistances(const std::vector<int>& access_sequence) {
    int n = access_sequence.size();
    Fenw fenw(n);  // 树状数组（时间戳范围1-n）
    std::unordered_map<int, int> last_occurrence;  // 地址->最后访问时间戳
    std::vector<int> distances(n, -1);  // 结果数组（-1表示∞）

    for (int i = 0; i < n; ++i) {
        int x = access_sequence[i];
        int t = i + 1;  // 当前时间戳（从1开始）

        if (last_occurrence.find(x) != last_occurrence.end()) {
            int p = last_occurrence[x];  // 上次访问时间戳
            
            // 删除旧时间戳
            fenw.update(p, -1);
            
            // 计算重用距离（开区间(p, t)的元素数量）
            int d = fenw.query(p + 1, t - 1);
            
            // 更新新时间戳
            fenw.update(t, 1);
            last_occurrence[x] = t;
            distances[i] = d;
        } else {
            // 首次访问（冷缺失）
            fenw.update(t, 1);
            last_occurrence[x] = t;
            // 保持distances[i] = -1 (∞)
        }
    }
    return distances;
}

int main() {
    // 测试用例1：基础测试
    std::vector<int> seq1 = {1, 2, 1, 3, 2};
    auto res1 = computeReuseDistances(seq1);
    std::cout << "Sequence [1,2,1,3,2]:\n";
    for (int d : res1) std::cout << d << " ";
    std::cout << "\nExpected: -1 -1 1 -1 2\n\n";

    // 测试用例2：全冷缺失
    std::vector<int> seq2 = {4, 5, 6};
    auto res2 = computeReuseDistances(seq2);
    std::cout << "Sequence [4,5,6]:\n";
    for (int d : res2) std::cout << d << " ";
    std::cout << "\nExpected: -1 -1 -1\n\n";

    // 测试用例3：重复访问相同元素
    std::vector<int> seq3 = {3, 3, 3, 3};
    auto res3 = computeReuseDistances(seq3);
    std::cout << "Sequence [3,3,3,3]:\n";
    for (int d : res3) std::cout << d << " ";
    std::cout << "\nExpected: -1 0 0 0\n\n";

    // 测试用例4：复杂访问模式
    std::vector<int> seq4 = {1, 2, 3, 4, 2, 1, 5, 3, 2};
    auto res4 = computeReuseDistances(seq4);
    std::cout << "Sequence [1,2,3,4,2,1,5,3,2]:\n";
    for (int d : res4) std::cout << d << " ";
    std::cout << "\nExpected: -1 -1 -1 -1 2 3 -1 4 3\n";

    return 0;
}
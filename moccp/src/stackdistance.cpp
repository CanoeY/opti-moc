#include <iostream>
#include <vector>
#include <algorithm>

using namespace std;

vector<int> computeStackDistances(const vector<int>& access_sequence) {
    vector<int> stack;     // LRU栈：栈底在开头，栈顶在末尾
    vector<int> distances; // 存储结果的栈距离

    for (int x : access_sequence) {
        // 检查当前元素x是否在栈中
        auto it = find(stack.begin(), stack.end(), x);
        
        if (it != stack.end()) {
            // 计算栈距离：栈顶到x位置的元素个数
            int idx = distance(stack.begin(), it);
            int dist = stack.size() - 1 - idx;
            distances.push_back(dist);
            
            // 从栈中移除x（保持其他元素顺序）
            stack.erase(it);
        } else {
            // 冷缺失（cold miss）用-1表示无穷大
            distances.push_back(-1);
        }
        
        // 将x压入栈顶（添加到向量末尾）
        stack.push_back(x);
    }
    
    return distances;
}

int main() {
    // 测试用例1：算法描述中的示例
    vector<int> sequence = {1, 2, 1, 3, 2};
    vector<int> result = computeStackDistances(sequence);
    
    cout << "Test case 1 [1,2,1,3,2]:\nDistances: ";
    for (int d : result) cout << d << " ";
    cout << "\nExpected:  -1 -1 1 -1 2" << endl;
    
    // 测试用例2：全冷缺失
    sequence = {4, 5, 6};
    result = computeStackDistances(sequence);
    
    cout << "\nTest case 2 [4,5,6]:\nDistances: ";
    for (int d : result) cout << d << " ";
    cout << "\nExpected:  -1 -1 -1" << endl;
    
    // 测试用例3：重复访问相同元素
    sequence = {3, 3, 3, 3};
    result = computeStackDistances(sequence);
    
    cout << "\nTest case 3 [3,3,3,3]:\nDistances: ";
    for (int d : result) cout << d << " ";
    cout << "\nExpected:  -1 0 0 0" << endl;
    
    // 测试用例4：更复杂的访问模式
    sequence = {1, 2, 3, 4, 2, 1, 5, 3, 2};
    result = computeStackDistances(sequence);
    
    cout << "\nTest case 4 [1,2,3,4,2,1,5,3,2]:\nDistances: ";
    for (int d : result) cout << d << " ";
    cout << "\nExpected:  -1 -1 -1 -1 2 3 -1 3 2" << endl;
    
    return 0;
}
/***
 *
 * Lyndon Factorization (Duval)
 * Splits a sequence into Lyndon words w1 >= w2 >= ... >= wk whose concatenation is the sequence
 *
 * Complexity: O(n), O(1) extra memory besides the output, the const char* overloads copy the input
 *
 * lyndon_factorization(s): start index of every factor in increasing order, empty for an empty s
 * lyndon_min_rotation(s): smallest index i such that s[i..] + s[..i) is the least rotation, 0 for an empty s
 *
 * Notes:
 *   - A Lyndon word is strictly smaller than each of its proper suffixes, the factorization is unique
 *   - Works on strings, vectors and any indexable container whose elements compare with <
 *   - char compares as unsigned char, as in std::string, so bytes 128 to 255 come after 'z'
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

/// char compares as unsigned char, the order of std::string::compare
template <typename Container>
auto lyndon_less(const Container& s){
    using V = decay_t<decltype(s[0])>;
    using T = conditional_t<is_same_v<V, char>, unsigned char, V>;
    return [](const T& x, const T& y){ return x < y; };
}

template <typename Container>
vector<int> lyndon_factorization(const Container& s){
    int n = s.size();
    vector<int> starts;
    auto less_than = lyndon_less(s);

    /// s[i, j) is a power of the Lyndon word s[i, i + j - k) plus a prefix of it, emit the full copies
    for (int i = 0; i < n;){
        int j = i + 1, k = i;
        while (j < n && !less_than(s[j], s[k])){
            if (less_than(s[k], s[j])) k = i;
            else k++;
            j++;
        }
        for (; i <= k; i += j - k) starts.push_back(i);
    }

    return starts;
}

vector<int> lyndon_factorization(const char* s){
    return lyndon_factorization(string(s));
}

template <typename Container>
int lyndon_min_rotation(const Container& s){
    int n = s.size(), best = 0;
    auto less_than = lyndon_less(s);

    /// best is the first copy of a repeated factor, so equal least rotations resolve to the smallest index
    for (int i = 0; i < n;){
        best = i;
        int j = i + 1, k = i;
        while (j < 2 * n && !less_than(s[j % n], s[k % n])){
            if (less_than(s[k % n], s[j % n])) k = i;
            else k++;
            j++;
        }
        while (i <= k) i += j - k;
    }

    return best;
}

int lyndon_min_rotation(const char* s){
    return lyndon_min_rotation(string(s));
}

int main(){
    assert((lyndon_factorization("banana") == vector<int>{0, 1, 3, 5}));                    /// b | an | an | a
    assert((lyndon_factorization("abracadabra") == vector<int>{0, 7, 10}));                 /// abracad | abr | a
    assert((lyndon_factorization(vector<int>{3, 1, 2, 1, 1}) == vector<int>{0, 1, 3, 4}));  /// any comparable elements

    assert(lyndon_min_rotation("banana") == 5);  /// abanan
    assert(lyndon_min_rotation("baba") == 1);    /// abab starts at both 1 and 3, the smaller index wins
    return 0;
}

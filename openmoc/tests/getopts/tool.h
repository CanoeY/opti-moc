#ifndef TOOL_H
#define TOOL_H

#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cctype>
#include <string>
#include <regex>
#include <set>

class Options;

std::string readfile(const std::string &path);
void writefile(const std::string &cfile, const std::string &ss);

template<typename T>
T from_string(const std::string& s) {
    std::istringstream is(s);
    T t;
    if (!(is >> t))
        throw std::logic_error("bad cast from " + s);
    return t;
}

bool isword(const std::string &str);
bool isblanks(const std::string &str);
std::string &&checkswapword(std::string &word);

std::string simplify(const std::string &str);
std::string trimback(const std::string &str);
std::string trimfront(const std::string &str);
std::string trim(const std::string &str);
template< typename Container>
std::string joint(const Container &vecstr, char split, bool skip = true);
std::vector<std::string> split(const std::string &str, char split, bool skip = true);
template< typename Fun >
std::vector<std::string> split(const std::string &str, char split, Fun fun, bool skip = true);



bool isfortranfmt(const std::string &str);
std::string doublef77line(std::string s);
void formatfortran77(const std::string &path, bool *ok);
std::string filesuffix(const std::string &s);

bool no_empty(const std::string &str);

std::set<std::string> readvfile(const std::string &path, bool tolow=false);
std::set<std::string> readvfile_string(const std::string &path, bool tolow=false);
std::set<std::string> readvfile(bool tolow=false);

std::set<std::string> replace( const std::set<std::string> &words, const Options &opts);
std::string str_tolower(const std::string &str);
std::set<std::string> exclude(const std::set<std::string> &words, const std::string &exfile, bool noncasesensitive);
std::set<std::string> remove_rx( const std::set<std::string> &words, const std::regex &r);
std::size_t max_len(const std::set<std::string> &x);

std::string endlchar();

void print_thread_affinity();

struct cluster_info{
    int clusters_count;
    std::vector<int> clusters_cores;
    void print() {
        printf("Clusters count: %d\n", clusters_count);
        for (int i = 0; i < clusters_count; ++i) {
            printf("Cluster %d cores: %d\n", i, clusters_cores[i]);
        }
    }
}; 


cluster_info get_cluster_info();

#endif // TOOL_H

#include "tool.h"
#include "option.h"
#include <cassert>
#include <fstream>
#include <iostream>
#include <sstream>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>

std::string readfile(const std::string &path)
{
    std::ifstream inout(path.c_str());

    char *buffer = NULL;
    if(! inout)
        throw std::runtime_error("! failed to access to file " + path);

    inout.seekg(0, inout.end);
    int length = inout.tellg();
    inout.seekg(0, inout.beg);
    buffer = new char[length];
    inout.read(buffer,length);

    std::string s(buffer,inout.gcount());
    delete [] buffer;
    return s;
}

void writefile(const std::string &cfile, const std::string &ss)
{
    std::fstream out(cfile,std::fstream::out);
    if( !out || ! out.write(ss.c_str(),ss.size()))
        throw std::runtime_error("! filed to write file:\n" + cfile);
}

std::string trimback(const std::string &str)
{
    std::size_t end=str.length();
    for(;end!=0&&isspace(str.at(end-1));--end);
    return str.substr(0,end);
}

std::string trimfront(const std::string &str)
{
    size_t i=0;
    for(;i<str.size() && isspace(str.at(i)); ++i);

    return str.substr(i);
}

std::string trim(const std::string &str)
{
    size_t i=0;
    for(;i<str.size() && isspace(str.at(i)); ++i);

    size_t end=str.size();
    while( end > 0 && isspace(str.at(end-1)))
        --end;

    return str.substr(i,end-i);
}

std::string simplify(const std::string &str)
{
    size_t beg=0;
    for(; beg<str.length() && isspace(str.at(beg)); ++beg);

    size_t end=str.length();
    for(;end>0 && isspace(str.at(end-1)); --end);

    std::string result;
    while( beg<end )
    {
        if( !isspace(str.at(beg)) )
        {
            result.push_back( str.at(beg));
            ++beg;
        }
        else
        {
            result.push_back(' ');
            ++beg;
            for(; beg<end && isspace(str.at(beg)); ++beg);
        }
    }
    return result;
}

bool isword(const std::string &str)
{
    if( str.empty() || ! (isalpha(str.at(0)) || str.at(0) == '_') )
        return false;

    for(std::size_t i=1; i<str.length(); ++i)
        if( ! ( isalnum(str.at(i)) || str.at(i) == '_') )
            return false;

    return true;
}

bool isblanks(const std::string &str)
{
    for(std::size_t i=0; i<str.length(); ++i)
        if( ! isspace(str.at(i))  )
            return false;
    return true;
}

template< typename Container>
std::string joint(const Container &vecstr, char split, bool skip)
{
    if(vecstr.empty())
        return std::move(std::string());

    std::string result;
    for(auto &substr: vecstr)
    {
        if( ! skip || ! isblanks(substr) )
        {
            result.append( substr );
            result.push_back(split);
        }
    }

    if(!result.empty()) result.pop_back();

    return result;
}

template std::string joint(const std::vector<std::string> &vecstr, char split, bool skip);
template std::string joint(const std::set<std::string> &vecstr, char split, bool skip);

std::vector<std::string> split(const std::string &str, char split, bool skip)
{
//    if(str.empty())
//        return std::move(std::vector<std::string>());

    std::vector<std::string> result;

    size_t pos = 0;
    size_t end;
    std::string substr;
    while( (end=str.find(split, pos)) != std::string::npos )
    {
        substr = std::move( str.substr(pos, end-pos) );
        if( ! skip || ! isblanks(substr) )
            result.push_back(substr);

        pos = end+1;
    }

    if(pos < str.length() && ( ! isblanks( substr=std::move( str.substr(pos) ) ) || ! skip ) )
        result.push_back(substr);

    return result;
}

template< typename Fun >
std::vector<std::string> split(const std::string &str, char split, Fun fun, bool skip)
{
//    if(str.empty())
//        return std::move(std::vector<std::string>());

    std::vector<std::string> result;

    size_t pos = 0;
    size_t end;
    std::string substr;
    while( (end=str.find(split, pos)) != std::string::npos )
    {
        substr = fun( str.substr(pos, end-pos) );
        if( ! skip || ! isblanks(substr) )
            result.push_back(substr);

        pos = end+1;
    }

    if(pos < str.length() && ( ! isblanks( substr = fun(str.substr(pos) ) ) || ! skip ) )
        result.push_back(substr);

    return result;
}

template std::vector<std::string> split(const std::string &str, char split, std::string &&fun(const std::string &), bool skip);

bool isfortranfmt(const std::string &s)
{ return std::regex_search(s,std::regex("(\n|^)\\s*!.*(\n|$)")); }

std::string filesuffix(const std::string &s)
{
    std::size_t pos = s.find_last_of('.');

    std::string result;
    if(pos == std::string::npos)
        return result;

    result = s.substr(pos+1);
    if(! isword(result))
        result.clear();
    return result;
}

std::string &&checkswapword(std::string &word)
{    
    assert( all_of(word.begin(),word.end(), [](const char &ch){return isalnum(ch) || ch == '_';}) );

    return std::move(word);
//    bool bl = false;
//    std::string wd;
//    for(size_t i=0; i<word.size(); ++i)
//    {
//        if( isalpha(word.at(i)) || word.at(i) == '_' )
//        {
//            if(bl)
//                return std::move(std::string());
//            bl = true;

//            size_t  j = i;
//            ++i;
//            for( ; i<word.size() && ( isalnum(word.at(i)) || word.at(i) == '_'); ++i);

//            wd = word.substr(j, i-j);
//        }
//    }
//    return wd;
}


std::string doublef77line(std::string s)
{
    assert(! s.empty());
    std::size_t pos = s.find_first_of(" ([,",s.length()/2);
    if( pos == std::string::npos)
        pos = s.length()/2;

    s.insert(pos, endlchar() + "     &");
    return s;
}

void formatfortran77(const std::string &path, bool *ok)
{
    std::ifstream in(path);
    if(! in) throw "! Failed access to " + path;

    *ok = false;
    std::string line;
    std::string s;
    while(getline(in,line))
    {
        if( isblanks(line) || line.front()=='C' ||line.front() == '!' || line.front() == '*' )
        {
            // comment line
            s.append(line);
            s.append(endlchar());
        }
        else
        {
            if(line.back() == '&' || line.back() == '$')
                line.pop_back();

            line = trimback(line);

            if( line.length() > 72)
            {
                *ok = true;
                s.append( doublef77line(line));
                s.append(endlchar());
            }
            else
            {
                s.append( line);
                s.append(endlchar());
            }
        }
    }

    in.close();

    std::ofstream out(path);
    if( !out || ! out.write(s.c_str(),s.size()))
        throw std::runtime_error("! filed to write file:\n" + path);
}

bool no_empty(const std::string &str)
{
    for(std::size_t i=0; i<str.length(); ++i)
        if( isspace(str.at(i)) )
            return false;

    return true;
}


std::size_t max_len(const std::set<std::string> &x)
{
    std::size_t length = 0;
    for(const auto &i:x)
        length = std::max(i.size(),length);
    return length;
}

std::set<std::string> remove_rx( const std::set<std::string> &words, const std::regex &r)
{
    std::set<std::string> st;
    for(auto &i:words)
        st.insert( regex_replace(i,r,"") );
    return st;
}

std::set<std::string> exclude(const std::set<std::string> &words, const std::string &exfile, bool noncasesensitive)
{
    std::set<std::string> exstr = readvfile(exfile,noncasesensitive);

    std::set<std::string> result;
    for(const std::string &i: words)
    {
        if (exstr.find(noncasesensitive ? str_tolower(i) : i) == exstr.end())
            result.insert(i);
    }

    return result;
}

std::string str_tolower(const std::string &str)
{
    std::string result;
    std::locale loc;
    for( std::string::size_type i=0; i<str.length(); ++i)
        result.push_back( tolower(str.at(i),loc));
    return result;
}

std::set<std::string> replace( const std::set<std::string> &words, const Options &opts)
{
    std::set<std::string> result;

    for(auto line: words)
    {
        if( opts.option_exist("-r") )
        {
            std::vector<std::string> values = split( opts.option_value("-r",0), ',');
            if(values.size() != 2)
                throw  std::logic_error("! options inputting errors");

            result.insert( regex_replace(line, std::regex(values[0]),values[1]));
        }
        else
        {
            if( !opts.option_exist("-a")  && !opts.option_exist("-p"))
                throw  std::logic_error("! invalid inputting");

            if( opts.option_exist("-p") ) line.insert(0,opts.option_value("-p",0));
            if( opts.option_exist("-a") ) line.append(opts.option_value("-a",0));

            result.insert(line);
        }
    }

    return result;
}

std::set<std::string> readvfile(const std::string &path, bool tolow)
{
    std::ifstream in(path);
    if( !in)
    {
        throw std::runtime_error( "! failed to access to file " + path);
    }

    std::set<std::string> result;

    std::string word;
    std::size_t linecount = 0;
    std::string line;
    while(getline(in,line))
    {
        ++linecount;
        word = simplify(line);
        if(word.empty())
            continue;

        if(any_of(word.begin(),word.end(),[](char ch){return std::isspace(ch);}) )
            continue;

        if(tolow) word = str_tolower(word);
        result.insert(word);
    }
    return result;
}

std::set<std::string> readvfile_string(const std::string &path, bool tolow)
{
    std::ifstream in(path);
    if( !in) throw std::runtime_error( "! failed to access to file " + path);

    std::set<std::string> result;
    std::string word;
    while(in >> word)
    {
        if(tolow) word = str_tolower(word);
        result.insert(word);
    }
    return result;
}

std::set<std::string> readvfile(bool tolow)
{
    std::set<std::string> result;

    std::string word;
    std::size_t linecount = 0;
    std::string line;
    while(getline(std::cin,line))
    {
        ++linecount;
        word = simplify(line);
        if(word.empty())
            continue;

        if(any_of(word.begin(),word.end(),[](char ch){return std::isspace(ch);}) )
            continue;

        if(tolow) word = str_tolower(word);
        result.insert(word);
    }
    return result;
}

std::string endlchar()
{
    std::ostringstream out;
    out << std::endl;
    return out.str();
}

void print_thread_affinity() {
    std::ifstream proc_status("/proc/self/status");
    std::string line;
    while (std::getline(proc_status, line)) {
        if (line.find("Cpus_allowed_list") != std::string::npos) {
            std::cout << line << std::endl;
            break;
        }
    }
}


cluster_info get_cluster_info() {
    cluster_info r;
    // 读取CPU可能的cluster数目
    std::ifstream cpu_possible("/sys/devices/system/cpu/possible");
    std::string line;
    std::getline(cpu_possible, line);
    cpu_possible.close();
    
    // 解析可能的CPU编号
    std::vector<int> possible_cpus;
    std::stringstream ss(line);
    std::string token;
    while (std::getline(ss, token, '-')) {
        possible_cpus.push_back(std::stoi(token));
    }
    
    r.clusters_count = possible_cpus.back() + 1; // 假设cluster编号从0开始

    // 获取每个cluster的核数
    r.clusters_cores.resize(r.clusters_count);
    for (int i = 0; i < r.clusters_count; ++i) {
        std::string path = "/sys/devices/system/cpu/cpu" + std::to_string(i) + "/topology/core_siblings_list";
        std::ifstream core_siblings(path);
        if (core_siblings.is_open()) {
            std::getline(core_siblings, line);
            core_siblings.close();
            
            // 解析核心兄弟列表
            std::vector<int> siblings;
            std::stringstream ss(line);
            while (std::getline(ss, token, ',')) {
                siblings.push_back(std::stoi(token));
            }
            
            r.clusters_cores[i] = siblings.size();
        }
    }
    return r;
}


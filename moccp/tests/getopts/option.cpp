
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <cassert>
#include <regex>
#include "tool.h"
#include "option.h"

using namespace std;

void Options::add_options(const initializer_list<pair<string, std::size_t>> &args)
{
    for (auto &str : args)
        add_options(str);
}

void Options::add_options(const pair<string, std::size_t> &fg)
{
    if (!no_empty(fg.first))
        throw invalid_argument("! invalid options setting");
    vector<string> flags = split(fg.first, '|');

    for (const string &i : flags)
        _optbl.insert({i, false});

    if (fg.second > 0)
    {
        _optv.push_back(vector<string>(fg.second));
        const std::size_t vidx = _optv.size() - 1;
        for (const string &i : flags)
            _optmap.insert({i, vidx});
    }
}

void Options::set_help_message(const string &text)
{
    _help = text;
}

string Options::help_message()
{
    return _help;
}

void Options::add_mutex_constraints(const initializer_list<string> &args)
{
    vector<string> mtx;
    for (auto i : args)
    {
        if (!no_empty(i))
            throw invalid_argument("! invalid mutex_constraints setting");
        vector<string> flags = split(i, '|');
        mtx.push_back(flags.front());
    }
    if (!mtx.empty())
        _mutex.push_back(mtx);
}

const vector<string> &Options::option_value(const string &flag) const
{
    vector<string> flags = split(flag, '|');
    return _optv[_optmap.at(flags.front())];
}

const string &Options::option_value(const string &flag, std::size_t i) const
{
    return option_value(flag).at(i);
}

bool Options::option_exist(const string &flag) const
{
    return _optbl.at(flag);
}

const vector<string> &Options::files() const
{
    return _files;
}
const string &Options::file(std::size_t i) const
{
    return _files.at(i);
}
std::size_t Options::filecount() const
{
    return _files.size();
}

std::size_t Options::options_size()
{
    size_t count = 0;
    for (const auto &i : _optbl)
        if (i.second)
            ++count;
    return count;
}

void Options::input(int argc, char **argv, bool ignore)
{
    if (argc < 2)
        return;

    vector<string> vs;
    for (int i = 1; i < argc; ++i)
        vs.push_back(argv[i]);

    if (vs.size() == 1 && (vs[0] == "-h" || vs[0] == "--help"))
    {
        cout << _help << endl;
        exit(EXIT_SUCCESS);
    }

    unsigned inc = 0;
    //        for some stupid compilers.
    //        for(auto it=vs.cbegin();it!=vs.cend(); ++it)
    for (std::size_t n = 0; n < vs.size(); ++n)
    {
        if (vs[n].front() != '-' && inc == 0)
        {
            _files.push_back(vs[n]);
            for (; n + 1 != vs.size() && vs[n + 1].front() != '-';)
                _files.push_back(vs[++n]);
            ++inc;
        }
        else if (_optbl.find(vs[n]) != _optbl.end())
        {
            if (_optbl.at(vs[n]))
                throw invalid_argument("! options overlapping");

            _optbl.at(vs[n]) = true;
            if (_optmap.find(vs[n]) == _optmap.end())
                continue;

            vector<string> &str = _option_value(vs[n]);

            std::size_t c = 0;
            for (; c < str.size() && n + 1 != vs.size() && vs[n + 1].front() != '-'; ++c)
                str[c] = vs[++n];
            if (c != str.size())
                throw invalid_argument("! invalid inputing");
        }
        else if (!ignore)
            throw invalid_argument("! invalid inputing");
    }

    // mutex
    for (auto v : _mutex)
    {
        std::size_t cnt = 0;
        for (auto i : v)
            if (_optbl.at(i))
                ++cnt;

        if (!v.empty() && cnt > 1)
            throw invalid_argument("! invalid inputing");
    }
}
vector<string> &Options::_option_value(const string &nm)
{
    return _optv[_optmap.at(nm)];
}

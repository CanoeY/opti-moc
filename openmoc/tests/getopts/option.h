#ifndef OPTION_H_
#define OPTION_H_

#include <vector>
#include <string>
#include <map>
#include "tool.h"

class Options
{
public:
    void add_options(const std::initializer_list<std::pair<std::string,std::size_t>> &args);
    void add_options(const std::pair<std::string,std::size_t> &fg);

    void set_help_message(const std::string &text);

    std::string help_message();

    void add_mutex_constraints(const std::initializer_list<std::string> &args);

    const std::vector<std::string> &option_value(const std::string &flag) const;

    const std::string &option_value(const std::string &flag,std::size_t i) const;

    bool option_exist(const std::string &flag) const;

    const std::vector<std::string> &files() const;
    const std::string &file(std::size_t i) const;
    std::size_t filecount() const;

    std::size_t options_size();

    void input(int argc, char **argv, bool ignore = false);

private:
    std::vector<std::string> &_option_value(const std::string &nm);

private:
    std::map<std::string, std::size_t> _optmap;
    std::vector< std::vector<std::string> > _optv;

    std::map<std::string, bool> _optbl;

    std::vector<std::string> _files;

    std::vector<std::vector<std::string> > _mutex;

    std::string _help;
};

#endif // OPTION_H_


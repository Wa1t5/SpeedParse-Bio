#include <string>
#include <string_view>
#include <optional>

namespace utils {
    bool getline_sv(std::string_view &source, std::string_view &destiny, char delim = '\n') {
        if (source.empty()) return false;
        std::size_t pos = source.find(delim);
        destiny = source.substr(0, pos);
        source.remove_prefix((pos == source.npos) ? source.size() : pos + 1);
        return true;
    }

    std::optional<std::string_view> getmatch_sv(std::string_view sv, std::string_view match, char delim = '\n') {
        auto start = sv.find(match);
        if (start == std::string_view::npos) return std::nullopt;
        start += match.size();
        auto end = sv.find(delim, start);
        auto start_to_end = (end == std::string_view::npos) ? std::string_view::npos : end - start;
        
        return sv.substr(start, start_to_end);
    }

    std::string replace_string(std::string_view str, std::string_view oldv, std::string_view newv) { 
        std::string final(str);

        if (oldv.empty()) return final;
    
        size_t pos = 0;

        while ((pos = final.find(oldv, pos) ) != std::string_view::npos) { 
            final.replace(pos, oldv.size(), newv);
            pos += newv.size();
        }

        return final;
    } 
}
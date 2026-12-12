#pragma once
#include "SHA256.h++"
#include <nlohmann/json.hpp>
#include <cmath>
#include <set>
#include <vector>
#include <limits>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <unistd.h>
namespace jade::cache {
using Json=nlohmann::json;
// Compact identifiers bind derived records to their payloads without publishing input file digests.
inline auto record_id(std::string_view payload) -> std::string {
    return sha256(payload).substr(0, 32);
}
inline auto read_json(const std::filesystem::path& path)->Json {
    if(std::filesystem::file_size(path)>16*1024*1024)throw std::runtime_error("reference cache exceeds 16 MiB limit");
    std::ifstream in(path);if(!in)throw std::runtime_error("cannot open reference cache: "+path.string());
    std::vector<std::set<std::string>> keys;
    return Json::parse(in,[&](int,Json::parse_event_t event,Json& value){
        if(event==Json::parse_event_t::object_start)keys.emplace_back();
        else if(event==Json::parse_event_t::object_end)keys.pop_back();
        else if(event==Json::parse_event_t::key && !keys.back().insert(value.get<std::string>()).second)
            throw std::runtime_error("duplicate key in reference cache");
        return true;
    });
}
inline void sync_directory(const std::filesystem::path& path) {
    const auto dir = path.empty() ? std::filesystem::path{"."} : path;
    const int fd = open(dir.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) throw std::runtime_error("cannot open reference cache directory: " + dir.string());
    int result;
    do { result = fsync(fd); } while (result != 0 && errno == EINTR);
    const int close_result = close(fd);
    if (result != 0 || close_result != 0)
        throw std::runtime_error("cannot fsync reference cache directory: " + dir.string());
}
// A completed, fsynced sibling is published by link(2): unlike rename, this
// cannot replace an existing destination, including a concurrent publisher.
inline void atomic_write(const std::filesystem::path& path,const Json& value) {
    auto temp=path.string()+".tmp.XXXXXX";std::vector<char> name(temp.begin(),temp.end());name.push_back(0);
    const int fd=mkstemp(name.data());if(fd<0)throw std::runtime_error("cannot create reference cache temporary file");
    bool opened=true;
    try {
        const auto text=value.dump(2)+"\n";std::size_t pos=0;
        while(pos<text.size()){const auto n=::write(fd,text.data()+pos,text.size()-pos);if(n<=0){if(n<0&&errno==EINTR)continue;throw std::runtime_error("cache write failed");}pos+=static_cast<std::size_t>(n);}
        if(fsync(fd)!=0)throw std::runtime_error("cache fsync failed");
        opened=false;if(close(fd)!=0)throw std::runtime_error("cache close failed");
        if(link(name.data(),path.c_str())!=0)throw std::runtime_error("cache publish refused (destination exists or link failed): "+path.string());
        unlink(name.data());
        try { sync_directory(path.parent_path()); }
        catch (...) {
            // This invocation owns the destination: link succeeded exclusively.
            unlink(path.c_str());
            throw;
        }
    }catch(...){if(opened)close(fd);unlink(name.data());throw;}
}
inline auto optional_number(double v)->Json {return std::isfinite(v)?Json(v):Json(nullptr);}
inline auto number(const Json& j,bool required=false)->double {
    if(j.is_null()&&!required)return std::numeric_limits<double>::quiet_NaN();
    if(!j.is_number())throw std::runtime_error("cache numeric field has wrong type");
    const auto v=j.get<double>();if(!std::isfinite(v))throw std::runtime_error("cache numeric field is nonfinite");return v;
}
inline auto integer(const Json& j,int lo,int hi)->int {
    if(!j.is_number_integer())throw std::runtime_error("cache integer field has wrong type");
    const auto n=j.get<std::int64_t>();if(n<lo||n>hi)throw std::runtime_error("cache integer out of range");return static_cast<int>(n);
}
inline auto boolean(const Json& j)->bool {if(!j.is_boolean())throw std::runtime_error("cache boolean has wrong type");return j.get<bool>();}
}

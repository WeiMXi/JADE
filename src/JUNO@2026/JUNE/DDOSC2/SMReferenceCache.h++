// Included inside the scanner's anonymous namespace after ProfileResult.
using CacheJson = jade::cache::Json;
void validate_reference(const ProfileResult& p) {
    if(!std::isfinite(p.chi2)||!std::isfinite(p.chi2_juno)||!std::isfinite(p.chi2_tao)
       ||p.stable_seeds<2||!std::isfinite(p.edm)||p.edm>kAdaptiveEdmThreshold
       ||p.flux_quality!=0||!std::isfinite(p.seed_spread)||p.seed_spread>kStableSeedSpread)
        throw std::runtime_error("standard reference failed original multiseed acceptance criteria");
    for(auto v:p.best_point)if(!std::isfinite(v))throw std::runtime_error("nonfinite reference best parameter");
}
CacheJson profile_json(const ProfileResult& p) {
    CacheJson j;
#define CACHE_FIELD(x) j[#x]=p.x
    CACHE_FIELD(failure);CACHE_FIELD(inner_attempted);CACHE_FIELD(best_status);CACHE_FIELD(best_finite_seed);
    CACHE_FIELD(quality);CACHE_FIELD(best_seed);CACHE_FIELD(converged_seeds);CACHE_FIELD(formal_seeds);
    CACHE_FIELD(stable_seeds);CACHE_FIELD(outlier_seeds);CACHE_FIELD(calls);CACHE_FIELD(flux_quality);
    CACHE_FIELD(flux_iterations);CACHE_FIELD(best_point);CACHE_FIELD(failure_counts);
#undef CACHE_FIELD
#define CACHE_NUMBER(x) j[#x]=jade::cache::optional_number(p.x)
    CACHE_NUMBER(best_finite);CACHE_NUMBER(best_usable);CACHE_NUMBER(best_finite_edm);
    CACHE_NUMBER(chi2);CACHE_NUMBER(chi2_juno);CACHE_NUMBER(chi2_tao);CACHE_NUMBER(seed_spread);
    CACHE_NUMBER(edm);CACHE_NUMBER(flux_stationarity);
#undef CACHE_NUMBER
    j["seeds"]=CacheJson::array();
    for(const auto& s:p.seeds)j["seeds"].push_back({{"attempted",s.attempted},{"chi2",jade::cache::optional_number(s.chi2)},
        {"edm",jade::cache::optional_number(s.edm)},{"status",s.status},{"calls",s.calls},{"formal",s.formal},
        {"usable",s.usable},{"inner_attempted",s.inner_attempted}});
    return j;
}
ProfileResult profile_from_json(const CacheJson& j) {
    using jade::cache::integer;using jade::cache::number;using jade::cache::boolean;
    ProfileResult p;
#define CACHE_INT(x,lo,hi) p.x=integer(j.at(#x),lo,hi)
    p.failure=static_cast<Failure>(integer(j.at("failure"),0,kFailureCount-1));
    p.inner_attempted=boolean(j.at("inner_attempted"));
    CACHE_INT(best_status,-1,100);CACHE_INT(best_finite_seed,-1,kSeedCount-1);CACHE_INT(quality,0,3);
    CACHE_INT(best_seed,0,kSeedCount-1);CACHE_INT(converged_seeds,0,kSeedCount);CACHE_INT(formal_seeds,0,kSeedCount);
    CACHE_INT(stable_seeds,2,kSeedCount);CACHE_INT(outlier_seeds,0,kSeedCount);CACHE_INT(calls,0,2147483647);
    CACHE_INT(flux_quality,0,1);CACHE_INT(flux_iterations,0,2147483647);
#undef CACHE_INT
#define CACHE_NUM(x,required) p.x=number(j.at(#x),required)
    CACHE_NUM(best_finite,true);CACHE_NUM(best_usable,true);CACHE_NUM(best_finite_edm,false);
    CACHE_NUM(chi2,true);CACHE_NUM(chi2_juno,true);CACHE_NUM(chi2_tao,true);CACHE_NUM(seed_spread,true);
    CACHE_NUM(edm,true);CACHE_NUM(flux_stationarity,true);
#undef CACHE_NUM
    const auto& point=j.at("best_point");const auto& failures=j.at("failure_counts");const auto& seeds=j.at("seeds");
    if(!point.is_array()||point.size()!=kDimension||!failures.is_array()||failures.size()!=kFailureCount
       ||!seeds.is_array()||seeds.size()!=kSeedCount)throw std::runtime_error("cache profile dimensions mismatch");
    for(int i=0;i<kDimension;++i)p.best_point[i]=number(point[i],true);
    for(int i=0;i<kFailureCount;++i)p.failure_counts[i]=integer(failures[i],0,2147483647);
    for(int i=0;i<kSeedCount;++i){auto& s=p.seeds[i];const auto& v=seeds[i];
        s.attempted=boolean(v.at("attempted"));s.formal=boolean(v.at("formal"));s.usable=boolean(v.at("usable"));
        s.inner_attempted=boolean(v.at("inner_attempted"));s.chi2=number(v.at("chi2"),s.usable);
        s.edm=number(v.at("edm"),s.usable);s.status=integer(v.at("status"),-1,100);s.calls=integer(v.at("calls"),0,2147483647);
        if(!s.attempted)throw std::runtime_error("reference must attempt all five seeds");
    }
    validate_reference(p);return p;
}
CacheJson reference_identity(const Options& o) {
    CacheJson groups=CacheJson::array();
    for(const auto& g:o.batch_groups)groups.push_back({{"ordering",joint::ordering_name(g.ordering)},
        {"case",static_cast<int>(g.scan_case)},{"dataset",dataset_name(g.dataset)}});
    const auto& f=o.flux;
    CacheJson config{{"data_mode",data_mode_name(o.data_mode)},{"tao_stat_model","pull-stat"},
        {"juno_days",o.data_mode==DataMode::Asimov?o.juno_days.value_or(kPredictionDays):0.0},
        {"tao_on_days",o.data_mode==DataMode::Asimov?o.tao_on_days.value_or(kPredictionDays):0.0},
        {"tao_off_days",o.data_mode==DataMode::Asimov?o.tao_off_days.value_or(kPredictionOffDays):0.0},
        {"modes",o.modes},{"chi_min",o.chi_min},{"chi_max",o.chi_max},{"flux_b2b_sigma",o.flux_b2b_sigma},
        {"unsupported_input_loss_threshold",o.unsupported_input_loss_threshold},
        {"flux",{f.model,f.isotope_envelope,f.constant_sigma,f.scale,f.min_mev,f.max_mev,f.width_mev,
                   f.reference_width_mev,f.tail_start_mev,f.tail_sigma}},
        {"reference_max_function_calls",std::max(3000,o.max_function_calls)},
        {"reference_policy","full-five-original-acceptance-v1"},
        {"reference_preparation","static-five-seed-disk-reducer-v1"},
        {"juno_reactor_normalization","flux-norm-near-and-distant-v1"},
        {"response_version","DD-minus-0.784-v1"}};
    const auto root=jade::paths::source_root();CacheJson files=CacheJson::object();
    // Conservative closure: every packaged experiment file, not merely
    // manifest labels. Includes nested glb/inc/flux/xsec dependencies.
    for(const auto& dir:{root/"experiments"}) {
        if(!std::filesystem::exists(dir))continue;
        std::vector<std::filesystem::path> paths;
        for(const auto& e:std::filesystem::recursive_directory_iterator(dir))if(e.is_regular_file())paths.push_back(e.path());
        std::sort(paths.begin(),paths.end());
        for(const auto& p:paths)files[std::filesystem::relative(p,root).generic_string()]=jade::cache::sha256_file(p);
    }
    const std::array<std::pair<std::string,std::filesystem::path>,5> inputs{{
        {"juno_input",o.juno_input}, {"juno_nl_input",o.juno_nl_input},
        {"tao_input",o.tao_input},{"tao_leakage_input",o.tao_leakage_input},
        {"detector_config",o.detector_config_file}}};
    for(const auto& [name,path]:inputs) files[name]=jade::cache::sha256_file(path);
    return {{"groups",groups},{"config",config},{"model_id",jade::cache::record_id(files.dump() + DDSCAN_PHYSICS_BUILD_SHA256)}};
}
std::vector<ProfileResult> parse_references(const CacheJson& j, const CacheJson& identity) {
    if(jade::cache::integer(j.at("schema_version"),1,1)!=1||j.at("identity")!=identity)
        throw std::runtime_error("reference cache identity/config/input/build/group mismatch");
    const auto& rows=j.at("references");
    if(!j.at("references_id").is_string() || j.at("references_id")!=jade::cache::record_id(rows.dump()))
        throw std::runtime_error("reference cache payload checksum mismatch");
    if(!rows.is_array()||rows.size()!=identity.at("groups").size())throw std::runtime_error("reference cache group count mismatch");
    std::vector<ProfileResult> result;
    for(std::size_t i=0;i<rows.size();++i){const auto& r=rows[i];
        if(jade::cache::integer(r.at("group_id"),0,17)!=static_cast<int>(i)||r.at("group")!=identity.at("groups")[i])
            throw std::runtime_error("reference cache group order/identity mismatch");
        result.push_back(profile_from_json(r.at("profile")));
    }return result;
}
std::vector<ProfileResult> load_references(const std::filesystem::path& path, const CacheJson& identity) {
    return parse_references(jade::cache::read_json(path), identity);
}
CacheJson collective_identity(const Options& o,int rank) {
    std::string text;if(rank==0)text=reference_identity(o).dump();
    int n=static_cast<int>(text.size());MPI_Bcast(&n,1,MPI_INT,0,MPI_COMM_WORLD);
    if(n<=0||n>16*1024*1024)throw std::runtime_error("invalid reference identity transport size");
    text.resize(n);MPI_Bcast(text.data(),n,MPI_CHAR,0,MPI_COMM_WORLD);return CacheJson::parse(text);
}

struct ReferenceTask {
    int id;
    [[nodiscard]] int group() const { return id / kSeedCount; }
    [[nodiscard]] int seed() const { return id % kSeedCount; }
};

template<class Work>
void for_reference_tasks(int rank, int ranks, int total, Work&& work) {
    for (long long task = rank; task < total; task += ranks)
        work(ReferenceTask{static_cast<int>(task)});
}

std::filesystem::path reference_shard_path(const std::filesystem::path& dir, ReferenceTask task) {
    return dir / std::format("seed-{:03}.json", task.id);
}

std::filesystem::path reference_shard_directory(const std::filesystem::path& output) {
    auto dir = output;
    dir += ".seeds";
    return dir;
}

void create_reference_shard_directory(const std::filesystem::path& output) {
    const auto dir = reference_shard_directory(output);
    if (std::filesystem::exists(output)) throw std::runtime_error("reference cache output already exists: " + output.string());
    if (!std::filesystem::create_directory(dir))
        throw std::runtime_error("reference shard directory already exists; use a fresh output: " + dir.string());
    jade::cache::sync_directory(dir.parent_path());
}

CacheJson seed_shard_json(const SeedFit& fit, std::string_view digest, ReferenceTask task) {
    const auto& s = fit.diagnostic;
    const CacheJson payload{{"identity_id",digest},{"group_id",task.group()},{"seed",task.seed()},
        {"chi2",jade::cache::optional_number(s.chi2)},{"edm",jade::cache::optional_number(s.edm)},
        {"status",s.status},{"calls",s.calls},{"attempted",s.attempted},{"formal",s.formal},{"usable",s.usable},
        {"candidate",fit.candidate ? CacheJson(*fit.candidate) : CacheJson(nullptr)},
        {"inner_attempted",s.inner_attempted},{"last_inner_quality",fit.inner_quality},
        {"last_inner_iterations",fit.inner_iterations},
        {"last_inner_stationarity",jade::cache::optional_number(fit.inner_stationarity)},
        {"last_failure",fit.failure},{"failure_counts",fit.failure_counts}};
    return {{"schema_version",1},{"payload",payload},{"payload_id",jade::cache::record_id(payload.dump())}};
}

SeedFit seed_from_shard(const CacheJson& document, std::string_view digest, ReferenceTask task) {
    using jade::cache::integer; using jade::cache::number; using jade::cache::boolean;
    const auto& p = document.at("payload");
    if (integer(document.at("schema_version"),1,1) != 1
        || document.at("payload_id") != jade::cache::record_id(p.dump())
        || p.at("identity_id") != digest
        || integer(p.at("group_id"),0,17) != task.group()
        || integer(p.at("seed"),0,kSeedCount-1) != task.seed())
        throw std::runtime_error("reference shard checksum/identity/task mismatch");
    SeedFit fit;
    auto& s = fit.diagnostic;
    s.attempted = boolean(p.at("attempted")); s.formal = boolean(p.at("formal"));
    s.usable = boolean(p.at("usable")); s.inner_attempted = boolean(p.at("inner_attempted"));
    s.chi2 = number(p.at("chi2")); s.edm = number(p.at("edm"));
    s.status = integer(p.at("status"),-1,100);
    s.calls = integer(p.at("calls"),0,std::numeric_limits<int>::max());
    fit.inner_quality = integer(p.at("last_inner_quality"),0,std::numeric_limits<int>::max());
    fit.inner_iterations = integer(p.at("last_inner_iterations"),0,std::numeric_limits<int>::max());
    fit.inner_stationarity = number(p.at("last_inner_stationarity"));
    fit.failure = static_cast<Failure>(integer(p.at("last_failure"),0,kFailureCount-1));
    const auto& candidate = p.at("candidate");
    const auto& counts = p.at("failure_counts");
    if (!candidate.is_null()) {
        if (!candidate.is_array() || candidate.size() != kDimension || !std::isfinite(s.chi2) || s.chi2 >= 1e12)
            throw std::runtime_error("invalid reference shard candidate");
        fit.candidate.emplace();
        for (int i = 0; i < kDimension; ++i) (*fit.candidate)[i] = number(candidate[i],true);
    }
    if (!counts.is_array() || counts.size() != kFailureCount || !s.attempted || s.usable != seed_usable(fit))
        throw std::runtime_error("invalid reference shard diagnostics");
    for (int i = 0; i < kFailureCount; ++i) fit.failure_counts[i] = integer(counts[i],0,std::numeric_limits<int>::max());
    return fit;
}

std::vector<SeedFits> load_reference_shards(const std::filesystem::path& dir, std::string_view digest, int groups) {
    std::vector<SeedFits> fits(groups);
    const auto end = std::filesystem::directory_iterator{};
    if (std::distance(std::filesystem::directory_iterator{dir}, end) != groups * kSeedCount)
        throw std::runtime_error("reference shard directory has missing or unexpected entries: " + dir.string());
    for_reference_tasks(0, 1, groups * kSeedCount, [&](ReferenceTask task) {
        const auto path = reference_shard_path(dir, task);
        try {
            fits[task.group()][task.seed()] = seed_from_shard(jade::cache::read_json(path), digest, task);
        } catch (const std::exception& e) {
            throw std::runtime_error("reference shard " + path.string() + ": " + e.what());
        }
    });
    return fits;
}

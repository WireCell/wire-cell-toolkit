#include "WireCellUtil/PointCloudDataset.h"
#include "WireCellUtil/Logging.h"

#include <memory>               // make_shared()

using namespace WireCell::PointCloud;

/*
 *  Dataset
 */

static void debug(const Dataset* ds, const std::string& ctx = "")
{
    return;
    // spdlog::debug("Dataset: {}x{} @ {} {}",
    //               ds->size(), ds->size_major(), (void*)ds, ctx);
}

Dataset::Dataset()
{
    debug(this, "default constructor");
}
    
Dataset::Dataset(const std::map<std::string, Array>& arrays)
{
    for (const auto& [n,a] : arrays) {
        add(n,a);
    }
    debug(this, "arrays constructor");
}

Dataset::Dataset(const Dataset& other)
    : m_store(other.m_store)
    , m_append_callbacks(other.m_append_callbacks)
    , m_metadata(other.m_metadata)
{
    debug(this, "copy constructor");
}

Dataset::Dataset(Dataset&& other)
    : m_store(std::move(other.m_store))
    , m_append_callbacks(std::move(other.m_append_callbacks))
    , m_metadata(std::move(other.m_metadata))

{
   debug(this, "move constructor");
}

Dataset Dataset::slice(size_t position, size_t count) const
{
    Dataset dslc;
    for (const auto& name : keys()) {
        dslc.add(name, get(name)->slice(position, count));
    }
    return dslc;
}
Dataset Dataset::slice(size_t position, size_t count, bool share)
{
    Dataset dslc;
    for (const auto& name : keys()) {
        dslc.add(name, get(name)->slice(position, count, share));
    }
    return dslc;
}

Dataset& Dataset::operator=(const Dataset& other)
{
    m_store = other.m_store;
    m_append_callbacks = other.m_append_callbacks;
    m_metadata = other.m_metadata;
    debug(this, "copy assignment");
    return *this;
}

Dataset& Dataset::operator=(Dataset&& other)
{
    std::swap(m_store, other.m_store);
    std::swap(m_append_callbacks, other.m_append_callbacks);
    std::swap(m_metadata, other.m_metadata);
    return *this;
}

Dataset::~Dataset()
{
    debug(this, "destructor");
}

void Dataset::add(const std::string& name, const Array& arr)
{
    if (m_store.size() && size_major() != arr.size_major()) {
        raise<ValueError>("major axis size mismatch when adding \"%s\" to dataset with %d arrays: have=%d got=%d", name, m_store.size(), size_major(), arr.size_major());
    }
    auto [it,inserted] = m_store.insert({name, std::make_shared<Array>(arr)});
    if (inserted) {
        return;
    }
    raise<ValueError>("array named \"%s\" already exists", name);
}
void Dataset::add(const std::string& name, Array&& arr)
{
    if (m_store.size() && size_major() != arr.size_major()) {
        raise<ValueError>("major axis size mismatch when adding \"%s\" to dataset with %d arrays: have=%d got=%d", name, m_store.size(), size_major(), arr.size_major());
    }
    auto [it,inserted] = m_store.insert({name, std::make_shared<Array>(std::move(arr))});
    if (inserted) {
        return;
    }
    raise<ValueError>("array named \"%s\" already exists", name);
}

Dataset::selection_t Dataset::selection(const name_list_t& names) 
{
    selection_t ret;
    for (const auto& name : names) {
        auto it = m_store.find(name);
        if (it == m_store.end()) {
            return selection_t();
        }
        ret.push_back(it->second);
    }
    return ret;
}
Dataset::const_selection_t Dataset::selection(const name_list_t& names) const
{
    const_selection_t ret;
    for (const auto& name : names) {
        auto it = m_store.find(name);
        if (it == m_store.end()) {
            return selection_t();
        }
        ret.push_back(it->second);
    }
    return ret;
}

Dataset Dataset::subset(const name_list_t& names) const
{
    Dataset ret;
    for (const auto& name : names) {
        auto it = m_store.find(name);
        if (it == m_store.end()) {
            return Dataset();
        }
        Array arr(*it->second);
        ret.add(name, std::move(arr));
    }
    return ret;
}
Dataset Dataset::subset(const std::vector<size_t>& indices, name_list_t names) const
{
    Dataset ret;
    if (names.empty()) {
        names = keys();
    }
    for (const auto& name : names) {
        auto it = m_store.find(name);
        if (it == m_store.end()) {
            return Dataset();
        }
        auto arr = it->second->slice(indices);
        if (0 == arr.size_major()) {
            return Dataset();
        }
        ret.add(name, std::move(arr));
    }
    return ret;
}

template<typename MapType>
auto map_keys(const MapType& m)
{
    std::vector<typename MapType::key_type> ret;
    for (const auto& [k,_] : m) {
        ret.push_back(k);
    }
    return ret;
}


Dataset::name_list_t difference(const Dataset::name_list_t& a, const Dataset::name_list_t& b)
{
    Dataset::name_list_t diff;
    std::set_difference(a.begin(), a.end(),
                        b.begin(), b.end(),
                        std::inserter(diff, diff.end()));
    return diff;
}

Dataset Dataset::zeros_like(size_t nmaj)
{
    Dataset ret;
    for (auto& [key, arr] : m_store) {
        ret.add(key, arr->zeros_like(nmaj));
    }
    return ret;
}

Dataset::name_list_t Dataset::keys() const
{
    name_list_t ret;
    ret.reserve(m_store.size());
    for (const auto& [k,_] : m_store) { // a map: the names come sorted
        ret.push_back(k);
    }
    return ret;
}
bool Dataset::has(const std::string& key) const
{
    return m_store.find(key) != m_store.end();
}
bool Dataset::same_keys(const Dataset& other) const
{
    return m_store.size() == other.m_store.size() &&
           std::equal(m_store.begin(), m_store.end(), other.m_store.begin(),
                      [](const auto& a, const auto& b) { return a.first == b.first; });
}
size_t Dataset::size_major() const
{
    if (m_store.empty()) {
        return 0;
    }
    return m_store.begin()->second->size_major();
}

Dataset::array_ptr Dataset::get(const std::string& name) const
{
    auto it = m_store.find(name);
    if (it == m_store.end()) {
        return nullptr;
    }
    return it->second;            
}

Dataset::mutable_array_ptr Dataset::get(const std::string& name) 
{
    auto it = m_store.find(name);
    if (it == m_store.end()) {
        return nullptr;
    }
    return it->second;            
}

void Dataset::append(const Dataset& tail)
{
    if (tail.empty()) {
        return;                 // nothing to append
    }

    const size_t nmaj_before = size_major();

    if (m_store.empty()) {      // we are nothing and become tail
        for (const auto& [key, arr] : tail.m_store) {
            add(key, *arr);
        }
    }
    else {                      // actual append
        // Both stores are sorted by name: one walk finds the partner of every
        // array, without copying the names.
        std::vector<const Array*> partner;
        std::vector<std::string> diff;
        partner.reserve(m_store.size());
        auto other = tail.m_store.begin();
        for (const auto& [key, arr] : m_store) {
            while (other != tail.m_store.end() && other->first < key) ++other;
            if (other != tail.m_store.end() && other->first == key) partner.push_back(other->second.get());
            else diff.push_back(key);
        }
        if (diff.size() > 0) {
            std::stringstream ss;
            for (const auto& one : diff) {
                ss << " " << one;
            }
            raise<ValueError>("missing keys in append: %d missing:%s", diff.size(), ss.str());
        }

        size_t nmaj = 0;            // check rectangular
        for (const auto& [key, arr] : tail.m_store) {
            if (nmaj == 0) {        // first
                nmaj = arr->size_major();
                continue;
            }
            if (arr->size_major() != nmaj) {
                raise<ValueError>("variation in major axis size in append: can not mix sizes %d and %d",
                                  nmaj, arr->size_major());
            }
        }

        auto from = partner.begin();
        for (auto& [key, arr] : m_store) {
            arr->append((*from++)->bytes());
        }
    }

    const size_t nmaj_after = size_major();

    for (auto cb : m_append_callbacks) {
        cb(nmaj_before, nmaj_after);
    }
}

// fixme: the append() above is a horrible copy-paste-hack from the
// append() below!  They are in danger of drifting apart.  Please fix
// so they share common code.  In haste, I leave this problem.

void Dataset::append(const std::map<std::string, Array>& tail)
{
    if (tail.empty()) {
        return;                 // nothing to append
    }

    const size_t nmaj_before = size_major();

    if (m_store.empty()) {      // we are nothing and become tail
        for (const auto& [key, arr] : tail) {
            add(key, arr);
        }
    }
    else {                      // actual append
        auto diff = difference(keys(), map_keys(tail));
        if (diff.size() > 0) {
            std::stringstream ss;
            for (auto one : diff) {
                ss << " " << one;
            }
            raise<ValueError>("missing keys in append: %d missing:%s", diff.size(), ss.str());
        }

        size_t nmaj = 0;            // check rectangular
        for (auto key : keys()) {
            auto it = tail.find(key);
            if (nmaj == 0) {        // first
                nmaj = it->second.size_major();
                continue;
            }
            const auto& arr = it->second;
            if (arr.size_major() != nmaj) {
                raise<ValueError>("variation in major axis size in append: can not mix sizes %d and %d",
                                  nmaj, arr.size_major());
            }
        }
        for (auto& [key, arr] : m_store) {
            auto it = tail.find(key);
            arr->append(it->second.bytes());
        }
    }

    const size_t nmaj_after = size_major();

    for (auto cb : m_append_callbacks) {
        cb(nmaj_before, nmaj_after);
    }
}

bool Dataset::operator==(Dataset const& other) const
{
    if (m_store.size() != other.m_store.size()) return false;
    for (const auto& [key, arr] : m_store) {
        auto oa = other.get(key);
        if (!oa) return false;
        if (*arr != *oa) {
            return false;
        }
    }
    if (this->metadata() != other.metadata()) {
        return false;
    }
    return true;
}

bool Dataset::operator!=(Dataset const& other) const
{
    return !(*this == other);
}

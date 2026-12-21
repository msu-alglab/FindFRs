#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <map>
#include <set>
#include <vector>
#include <algorithm>
#include <array>
#include <execution>
#include <functional>
#include <tuple>
#include <iterator>
#include <thread>
#include <queue>
#include <mutex>
#include <condition_variable>
#include <atomic>
#include <cmath>
#include <cerrno>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <charconv>
#include <cctype>
#include <string_view>
#include <tbb/concurrent_unordered_map.h>
#include <tbb/concurrent_hash_map.h>
#include <tbb/parallel_sort.h>

std::string cuttleFishPrefix;
int kappa = 1;
double alpha = 0.8;
int minSupport = 20;
int minAvgLen = 100;
int kSize;

unsigned int nThreads;

std::map<uint64_t, uint32_t> nodeIDToLen;

struct NodeVisit {
    uint64_t id;
    bool reverse;
};

struct NodeBoundaries {
    // Slots: forward prefix/suffix, then reverse-complement prefix/suffix.
    std::array<uint64_t, 4> packed{};
    uint8_t fallbackMask = 0;
};

struct FRVariant {
    std::string key;
    std::vector<NodeVisit> path;
};

std::map<uint64_t, NodeBoundaries> nodeBoundaries;
std::map<std::pair<uint64_t, uint8_t>, std::string> fallbackBoundaries;

struct MyPairHasher {
    std::size_t operator()(const std::pair<uint64_t, uint64_t>& p) const {
        return std::hash<uint64_t>{}(p.first) ^ (std::hash<uint64_t>{}(p.second) << 1);
    }
};
tbb::concurrent_unordered_map<std::pair<uint64_t, uint64_t>, std::atomic<uint64_t>, MyPairHasher> pairSupport;

tbb::concurrent_hash_map<uint64_t, std::vector<std::tuple<uint64_t, uint64_t, uint64_t>>> frSupport;

tbb::concurrent_hash_map<uint64_t, std::vector<std::tuple<uint64_t, uint64_t, uint64_t>>> pathFRsup;

tbb::concurrent_hash_map<uint64_t, uint64_t> frTotalLen;

std::map<uint64_t, u_int32_t> frID;
std::map<uint64_t, std::vector<FRVariant>> frVar;

std::map<uint64_t, uint64_t> parentMap;
std::map<uint64_t, uint64_t> sizeMap;

int parsePositiveInt(const char* value, const char* name) {
    char* end = nullptr;
    errno = 0;
    long parsed = std::strtol(value, &end, 10);
    if (errno == ERANGE || end == value || *end != '\0' ||
        parsed < 1 || parsed > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(std::string("Invalid ") + name + ": " + value);
    }
    return static_cast<int>(parsed);
}

double parseAlpha(const char* value) {
    char* end = nullptr;
    errno = 0;
    double parsed = std::strtod(value, &end);
    if (errno == ERANGE || end == value || *end != '\0' ||
        !std::isfinite(parsed) || parsed <= 0.0 || parsed > 1.0) {
        throw std::invalid_argument(std::string("Invalid alpha: ") + value);
    }
    return parsed;
}

class ThreadPool {
    std::vector<std::thread> workers;
    std::queue<std::function<void()>> tasks;
    std::mutex queue_mutex;
    std::condition_variable condition;
    bool stop = false;
    std::atomic<int> active_tasks{0};

public:
    ThreadPool(size_t threads) {
        if (threads == 0) {
            throw std::invalid_argument("Thread pool requires at least one thread");
        }
        for(size_t i = 0; i < threads; ++i)
            workers.emplace_back([this] {
                for(;;) {
                    std::function<void()> task;
                    {
                        std::unique_lock<std::mutex> lock(this->queue_mutex);
                        this->condition.wait(lock, [this]{ return this->stop || !this->tasks.empty(); });
                        if(this->stop && this->tasks.empty()) return;
                        task = std::move(this->tasks.front());
                        this->tasks.pop();
                    }
                    active_tasks++;
                    task();
                    active_tasks--;
                    condition.notify_all();
                }
            });
    }

    template<class F, class... Args>
    void enqueue(F&& f, Args&&... args) {
        auto task = std::bind(std::forward<F>(f), std::forward<Args>(args)...);
        {
            std::unique_lock<std::mutex> lock(queue_mutex);
            tasks.emplace([task]() { task(); });
        }
        condition.notify_one();
    }

    void wait() {
        std::unique_lock<std::mutex> lock(queue_mutex);
        condition.wait(lock, [this] {
            return tasks.empty() && active_tasks.load() == 0;
        });
    }

    ~ThreadPool() {
        {
            std::unique_lock<std::mutex> lock(queue_mutex);
            condition.wait(lock, [this] {
                return tasks.empty() && active_tasks.load() == 0;
            });
            stop = true;
        }
        condition.notify_all();
        for(std::thread &worker: workers) {
            if(worker.joinable()) worker.join();
        }
    }
};


uint64_t find(uint64_t i) {
    // Path compression keeps repeated cluster lookups shallow.
    if (parentMap[i] != i) {
        parentMap[i] = find(parentMap[i]);
    }
    return parentMap[i];
}

void unionSets(uint64_t i, uint64_t j){
    if (find(i) != find(j)){
        // Merge component roots and keep the aggregate node count on the new root.
        sizeMap[find(i)] += sizeMap[find(j)];
        parentMap[find(j)] = find(i);
    }
}

char complementBase(char base) {
    switch (static_cast<char>(std::toupper(static_cast<unsigned char>(base)))) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        case 'U': return 'A';
        case 'R': return 'Y';
        case 'Y': return 'R';
        case 'S': return 'S';
        case 'W': return 'W';
        case 'K': return 'M';
        case 'M': return 'K';
        case 'B': return 'V';
        case 'D': return 'H';
        case 'H': return 'D';
        case 'V': return 'B';
        case 'N': return 'N';
        default:
            throw std::runtime_error(std::string("Unsupported nucleotide in node label: ") + base);
    }
}

std::string reverseComplement(std::string_view sequence) {
    std::string result;
    result.reserve(sequence.size());
    for (auto it = sequence.rbegin(); it != sequence.rend(); ++it) {
        result.push_back(complementBase(*it));
    }
    return result;
}

void storeBoundary(uint64_t node, uint8_t slot, std::string sequence) {
    uint64_t packed = 0;
    // Two bits per A/C/G/T base make boundaries up to 32 bases exact in one word.
    bool canPack = sequence.size() <= 32;
    if (canPack) {
        for (char base : sequence) {
            packed <<= 2;
            switch (static_cast<char>(std::toupper(static_cast<unsigned char>(base)))) {
                case 'A': packed |= 0; break;
                case 'C': packed |= 1; break;
                case 'G': packed |= 2; break;
                case 'T': packed |= 3; break;
                default: canPack = false; break;
            }
            if (!canPack) {
                break;
            }
        }
    }

    NodeBoundaries& boundaries = nodeBoundaries[node];
    if (canPack) {
        boundaries.packed[slot] = packed;
        return;
    }
    // Keep longer or ambiguous boundaries verbatim rather than relying on hashes.
    boundaries.fallbackMask |= static_cast<uint8_t>(1U << slot);
    std::transform(sequence.begin(), sequence.end(), sequence.begin(),
                   [](unsigned char base) {
                       return static_cast<char>(std::toupper(base));
                   });
    fallbackBoundaries[{node, slot}] = std::move(sequence);
}

bool sameBoundary(uint64_t leftNode, uint8_t leftSlot,
                  uint64_t rightNode, uint8_t rightSlot) {
    const NodeBoundaries& left = nodeBoundaries.at(leftNode);
    const NodeBoundaries& right = nodeBoundaries.at(rightNode);
    const bool leftFallback = (left.fallbackMask & (1U << leftSlot)) != 0;
    const bool rightFallback = (right.fallbackMask & (1U << rightSlot)) != 0;
    if (leftFallback != rightFallback) {
        return false;
    }
    if (leftFallback) {
        return fallbackBoundaries.at({leftNode, leftSlot}) ==
               fallbackBoundaries.at({rightNode, rightSlot});
    }
    return left.packed[leftSlot] == right.packed[rightSlot];
}

bool nodesOverlap(const NodeVisit& left, const NodeVisit& right) {
    const uint8_t leftSuffix = left.reverse ? 3 : 1;
    const uint8_t rightPrefix = right.reverse ? 2 : 0;
    return sameBoundary(left.id, leftSuffix, right.id, rightPrefix);
}

void readSeg() {
    std::ios::sync_with_stdio(false);
    std::ifstream inputFile(cuttleFishPrefix + ".cf_seg", std::ios::in | std::ios::binary);
    std::vector<char> buf(1 << 26); // 64 MiB input buffer
    inputFile.rdbuf()->pubsetbuf(buf.data(), buf.size());
    if (!inputFile.is_open()) {
        throw std::runtime_error("Unable to open input file: " + cuttleFishPrefix + ".cf_seg");
    }
    std::string line;
    uint64_t numNodes = 0;
    kSize = INT32_MAX;
    while (std::getline(inputFile, line)) { 
        std::stringstream ss(line);
        uint64_t node;
        std::string label;
        ss >> node >> label;
        if (!ss || node == 0 || label.empty()) {
            throw std::runtime_error("Malformed line in " + cuttleFishPrefix +
                                     ".cf_seg: " + line);
        }
        nodeIDToLen[node] = label.size();
        parentMap[node] = node;
        sizeMap[node] = 1;
        kSize = std::min(kSize, static_cast<int>(label.size()));
        numNodes++;
    }
    if (inputFile.bad()) {
        throw std::runtime_error("Error while reading " + cuttleFishPrefix + ".cf_seg");
    }
    if (numNodes == 0) {
        throw std::runtime_error("Input file contains no nodes: " + cuttleFishPrefix + ".cf_seg");
    }
    std::cout << "Number of nodes read: " << numNodes << ", k determined: " << kSize << std::endl;
    inputFile.close();

    // The first pass establishes k; the second retains only oriented boundary signatures.
    inputFile.clear();
    inputFile.open(cuttleFishPrefix + ".cf_seg", std::ios::in | std::ios::binary);
    if (!inputFile.is_open()) {
        throw std::runtime_error("Unable to reopen input file: " + cuttleFishPrefix + ".cf_seg");
    }
    const size_t overlapLength = static_cast<size_t>(kSize - 1);
    while (std::getline(inputFile, line)) {
        std::stringstream ss(line);
        uint64_t node;
        std::string label;
        ss >> node >> label;
        if (!ss || nodeIDToLen.find(node) == nodeIDToLen.end()) {
            throw std::runtime_error("Malformed line in " + cuttleFishPrefix +
                                     ".cf_seg: " + line);
        }
        if (label.size() != nodeIDToLen.at(node)) {
            throw std::runtime_error("Node length changed while reading " +
                                     cuttleFishPrefix + ".cf_seg");
        }
        const std::string prefix = label.substr(0, overlapLength);
        const std::string suffix = label.substr(label.size() - overlapLength);
        storeBoundary(node, 0, prefix);
        storeBoundary(node, 1, suffix);
        storeBoundary(node, 2, reverseComplement(suffix));
        storeBoundary(node, 3, reverseComplement(prefix));
    }
    if (inputFile.bad()) {
        throw std::runtime_error("Error while reading " + cuttleFishPrefix + ".cf_seg");
    }
}

struct Data {
    std::string name;
    std::vector<NodeVisit> path;
};

bool parseDataLine(const std::string& line, Data& r) {
    std::istringstream row(line);
    if (!(row >> r.name)) {
        return false;
    }
    r.path.clear();
    std::string token;
    bool pendingOrientation = false;
    bool hasPendingOrientation = false;
    while (row >> token) {
        // Accept unsigned IDs and signs attached to a node or following it.
        if (token == "+" || token == "-") {
            const bool reverse = token == "-";
            if (r.path.empty()) {
                pendingOrientation = reverse;
                hasPendingOrientation = true;
            } else {
                r.path.back().reverse = reverse;
            }
            continue;
        }

        bool reverse = hasPendingOrientation ? pendingOrientation : false;
        hasPendingOrientation = false;
        std::string_view idText(token);
        if (idText.front() == '+' || idText.front() == '-') {
            reverse = idText.front() == '-';
            idText.remove_prefix(1);
        }
        if (!idText.empty() &&
            (idText.back() == '+' || idText.back() == '-')) {
            reverse = idText.back() == '-';
            idText.remove_suffix(1);
        }
        uint64_t id = 0;
        const char* begin = idText.data();
        const char* end = begin + idText.size();
        auto parsed = std::from_chars(begin, end, id);
        if (idText.empty() || parsed.ec != std::errc() || parsed.ptr != end || id == 0) {
            throw std::runtime_error("Malformed node token in path " + r.name + ": " + token);
        }
        r.path.push_back({id, reverse});
    }
    if (hasPendingOrientation) {
        throw std::runtime_error("Path orientation is missing a node in path " + r.name);
    }
    return true;
}

void readSeq(std::function<void(std::string, uint64_t, std::vector<NodeVisit>)> processPath,
             bool parallel = true) {
    ThreadPool pool(std::max<size_t>(1, nThreads - 1));
    std::ios::sync_with_stdio(false);
    std::ifstream inputFile(cuttleFishPrefix + ".cf_seq", std::ios::in | std::ios::binary);
    std::vector<char> buf(1 << 26); // 64 MiB input buffer
    inputFile.rdbuf()->pubsetbuf(buf.data(), buf.size());
    if (!inputFile.is_open()) {
        throw std::runtime_error("Unable to open input file: " + cuttleFishPrefix + ".cf_seq");
    }
    uint64_t pathNum = 0, nodeCount = 0, prevNodeCount = 0;
    uint64_t blockCount = 0;
    std::cout << "reading paths (. per 10^9 nodes): "; 
    std::cout.flush();

    std::string line;
    Data data;
    while (std::getline(inputFile, line)) {
        if (!parseDataLine(line, data)) {
            continue;
        }
        if (data.path.empty()) {
            throw std::runtime_error("Path contains no nodes: " + data.name);
        }
        std::vector<NodeVisit> block;
        uint64_t blockIndex = 0;
        auto submitBlock = [&] {
            if (block.empty()) {
                return;
            }
            std::string blockName = data.name + ":" + std::to_string(blockIndex++);
            if (parallel) {
                pool.enqueue(processPath, std::move(blockName), pathNum, std::move(block));
            } else {
                processPath(std::move(blockName), pathNum, std::move(block));
            }
            // Each gap-separated block gets its own support key in later passes.
            ++pathNum;
            ++blockCount;
            block.clear();
        };
        for (const NodeVisit& visit : data.path) {
            if (nodeIDToLen.find(visit.id) == nodeIDToLen.end()) {
                throw std::runtime_error("Unknown node " + std::to_string(visit.id) +
                                         " in path " + data.name);
            }
            // A gap ends this block so no FR window can cross the missing sequence.
            if (!block.empty() && !nodesOverlap(block.back(), visit)) {
                submitBlock();
            }
            block.push_back(visit);
        }
        submitBlock();

        prevNodeCount = nodeCount;
        nodeCount += data.path.size();
        if (nodeCount/1000000000 - prevNodeCount/1000000000 >= 1) {
            for (uint64_t i = 0; i < nodeCount/1000000000 - prevNodeCount/1000000000; ++i) {
                std::cout << "."; 
            }
            std::cout.flush();
        }
    }
    if (parallel) {
        pool.wait();
    }
    if (inputFile.bad()) {
        throw std::runtime_error("Error while reading " + cuttleFishPrefix + ".cf_seq");
    }
    if (blockCount == 0) {
        throw std::runtime_error("Input file contains no paths: " + cuttleFishPrefix + ".cf_seq");
    }
    std::cout << "done" << std::endl;
    inputFile.close(); 
}

void processPathPairs(std::string pathName, uint64_t pathNum, std::vector<NodeVisit> path) {
    // Track cluster recurrence distances and score pairs over their kappa-bounded spans.
    // lMap/lsMap track active cluster windows; dMap/dsMap track candidate pair spans.
    std::map<uint64_t, uint64_t> lMap;
    std::map<uint64_t, uint64_t> lsMap;
    std::map<std::pair<uint64_t, uint64_t>, uint64_t> dMap;
    std::map<std::pair<uint64_t, uint64_t>, uint64_t> dsMap;
    for (size_t i = 0; i < path.size(); ++i) {
        uint64_t node = find(path[i].id);
        if (lMap.find(node) == lMap.end()) {
            lMap[node] = 0;
            lsMap[node] = i;
        }
        for (auto it = lMap.begin(); it != lMap.end(); ++it) {
            if (it->first != node) {
                std::pair<uint64_t, uint64_t> pairKey = std::make_pair(std::min(it->first, node), std::max(it->first, node));
                if (dMap.find(pairKey) == dMap.end()) {
                    dMap[pairKey] = 0;
                    dsMap[pairKey] = lsMap[it->first];
                }
            }
        }
        for (auto it = lMap.begin(); it != lMap.end(); ) {
            if (it->first == node) {
                it->second = 0;
                ++it;
            } else {
                it->second++;
                if (it->second > kappa) {
                    lsMap.erase(it->first);
                    it = lMap.erase(it);
                }
                else {
                    ++it;
                }
            }
        }
        for (auto it = dMap.begin(); it != dMap.end(); ) {
            if (it->first.first == node || it->first.second == node) {
                it->second = 0;
            } else {
                it->second++; 
            }
            if (it->second > kappa || i == path.size() - 1) {
                int start = dsMap[it->first];
                int end = i - it->second;
                std::set<uint64_t> uniqueNodes;
                for (int j = start; j <= end; ++j) {
                    if (find(path[j].id) == find(it->first.first) ||
                        find(path[j].id) == find(it->first.second)) {
                        uniqueNodes.insert(path[j].id);
                    }
                }
                // A pair is supported only if its span covers enough distinct nodes from both clusters.
                if (uniqueNodes.size() >= alpha * (sizeMap[it->first.first] + sizeMap[it->first.second])) {
                    pairSupport[it->first]++;
                }
                dsMap.erase(it->first);
                it = dMap.erase(it);
            }
            else {
                ++it;
            }
        }
    }
}

void processPathFRs(std::string pathName, uint64_t pathNum, std::vector<NodeVisit> path) {
    // Keep each cluster's active window until its recurrence gap exceeds kappa.
    std::map<uint64_t, uint64_t> lMap;
    std::map<uint64_t, uint64_t> lsMap;
    for (size_t i = 0; i < path.size(); ++i) {
        uint64_t node = find(path[i].id);
        if (lMap.find(node) == lMap.end()) {
            lMap[node] = 0;
            lsMap[node] = i;
        }
        for (auto it = lMap.begin(); it != lMap.end(); ) {
            if (it->first == node) {
                it->second = 0;
            } else {
                it->second++;
            }
            if (it->second > kappa || i == path.size() - 1) {
                uint64_t start = lsMap[it->first];
                uint64_t end = i - it->second;
                std::set<uint64_t> uniqueNodes;
                for (uint64_t j = start; j <= end; ++j) {
                    if (find(path[j].id) == find(it->first)) {
                        uniqueNodes.insert(path[j].id);
                    }
                }
                // Count this span as an FR occurrence only when it covers enough of its cluster.
                if (uniqueNodes.size() >= alpha * sizeMap[it->first]) {
                    tbb::concurrent_hash_map<uint64_t, std::vector<std::tuple<uint64_t, uint64_t, uint64_t>>>::accessor acc;
                    frSupport.insert(acc, it->first);
                    acc->second.push_back(std::make_tuple(pathNum, start, end));
                }
                lsMap.erase(it->first);
                it = lMap.erase(it);
            } else {
                ++it;
            }
        }
    }
}


void processPathFRLen(std::string pathName, uint64_t pathNum, std::vector<NodeVisit> path) {
    tbb::concurrent_hash_map<uint64_t, std::vector<std::tuple<uint64_t, uint64_t, uint64_t>>>::const_accessor pathAcc;
    if (pathFRsup.find(pathAcc, pathNum)) {
        for (const auto& entry : pathAcc->second) {
            uint64_t fr = std::get<0>(entry);
            uint64_t start = std::get<1>(entry);
            uint64_t end = std::get<2>(entry);
            uint64_t length;
            // Sum label lengths and subtract each verified k-1 overlap.
            for (uint64_t i = start; i <= end; ++i) {
                if (i == start) {
                    length = nodeIDToLen.at(path[i].id);
                } else {
                    length += nodeIDToLen.at(path[i].id) - (kSize - 1);
                }
            } 
            tbb::concurrent_hash_map<uint64_t, uint64_t>::accessor acc;
            frTotalLen.insert(acc, fr);
            acc->second += length;
        }
    }
}

std::string makeWalkKey(const std::vector<NodeVisit>& path) {
    std::string key;
    for (const NodeVisit& visit : path) {
        key += std::to_string(visit.id);
        key += visit.reverse ? '-' : '+';
        key += ',';
    }
    return key;
}

std::vector<NodeVisit> canonicalWalk(const std::vector<NodeVisit>& path) {
    // Use one stable representation for a walk and its reverse-complement traversal.
    std::vector<NodeVisit> reversePath;
    reversePath.reserve(path.size());
    for (auto it = path.rbegin(); it != path.rend(); ++it) {
        reversePath.push_back({it->id, !it->reverse});
    }
    if (makeWalkKey(reversePath) < makeWalkKey(path)) {
        return reversePath;
    }
    return path;
}

void processPathFRVars(std::string pathName, uint64_t pathNum, std::vector<NodeVisit> path) {
    tbb::concurrent_hash_map<uint64_t, std::vector<std::tuple<uint64_t, uint64_t, uint64_t>>>::const_accessor pathAcc;
    if (pathFRsup.find(pathAcc, pathNum)) {
        for (const auto &entry : pathAcc->second) {
            uint64_t fr = std::get<0>(entry);
            uint64_t start = std::get<1>(entry);
            uint64_t end = std::get<2>(entry);
            if (frID.find(fr) == frID.end()) {
                continue;
            }
            std::vector<NodeVisit> subpath(path.begin() + start, path.begin() + end + 1);
            subpath = canonicalWalk(subpath);
            std::string pathSegment = makeWalkKey(subpath);
            auto& variants = frVar[fr];
            auto found = std::find_if(variants.begin(), variants.end(),
                                      [&pathSegment](const FRVariant& variant) {
                                          return variant.key == pathSegment;
                                      });
            if (found == variants.end()) {
                variants.push_back({std::move(pathSegment), std::move(subpath)});
            }
        }
    }
}

std::map<uint64_t, std::string> readNodeSequences() {
    // Full node labels are needed only when reconstructing final FASTA records.
    const std::string inputName = cuttleFishPrefix + ".cf_seg";
    std::ifstream inputFile(inputName, std::ios::in | std::ios::binary);
    if (!inputFile.is_open()) {
        throw std::runtime_error("Unable to reopen input file: " + inputName);
    }
    std::map<uint64_t, std::string> sequences;
    std::string line;
    while (std::getline(inputFile, line)) {
        std::stringstream ss(line);
        uint64_t node;
        std::string sequence;
        ss >> node >> sequence;
        if (!ss || nodeIDToLen.find(node) == nodeIDToLen.end() ||
            sequence.size() != nodeIDToLen.at(node)) {
            throw std::runtime_error("Malformed line in " + inputName + ": " + line);
        }
        std::transform(sequence.begin(), sequence.end(), sequence.begin(),
                       [](unsigned char base) {
                           return static_cast<char>(std::toupper(base));
                       });
        if (!sequences.emplace(node, std::move(sequence)).second) {
            throw std::runtime_error("Duplicate node in " + inputName + ": " +
                                     std::to_string(node));
        }
    }
    if (inputFile.bad()) {
        throw std::runtime_error("Error while reading " + inputName);
    }
    if (sequences.size() != nodeIDToLen.size()) {
        throw std::runtime_error("Node count changed while reading " + inputName);
    }
    return sequences;
}

std::string buildFRVSequence(const std::vector<NodeVisit>& path,
                             const std::map<uint64_t, std::string>& sequences) {
    std::string sequence;
    for (size_t i = 0; i < path.size(); ++i) {
        const std::string& label = sequences.at(path[i].id);
        const std::string oriented = path[i].reverse ? reverseComplement(label) : label;
        if (i == 0) {
            sequence = oriented;
        } else {
            // The overlap was verified during path splitting; append only new bases.
            sequence.append(oriented, static_cast<size_t>(kSize - 1), std::string::npos);
        }
    }
    return sequence;
}

void writeFasta(const std::string& outputFileName) {
    const auto sequences = readNodeSequences();
    std::ofstream outputFile(outputFileName);
    if (!outputFile.is_open()) {
        throw std::runtime_error("Unable to open output file: " + outputFileName);
    }
    for (const auto& entry : frVar) {
        const auto id = frID.find(entry.first);
        if (id == frID.end()) {
            continue;
        }
        for (size_t variant = 0; variant < entry.second.size(); ++variant) {
            const std::string sequence = buildFRVSequence(entry.second[variant].path, sequences);
            outputFile << ">FR" << id->second << "_var" << variant << '\n';
            for (size_t start = 0; start < sequence.size(); start += 80) {
                outputFile << sequence.substr(start, 80) << '\n';
            }
        }
    }
    if (!outputFile) {
        throw std::runtime_error("Error while writing output file: " + outputFileName);
    }
}

void clusterNodes() {
    uint64_t mergedCount;
    bool foundMerge = true;
    u_int64_t lastSize = 0;
    std::map<uint64_t, bool> marked;
    while (foundMerge) {
        pairSupport.clear();
        marked.clear();
        std::vector<std::pair<std::pair<uint64_t, uint64_t>, uint64_t>> pairSupVec;
        pairSupVec.clear();
        if (lastSize > 0) {
            pairSupVec.reserve(lastSize);
        }
        mergedCount = 0;
        foundMerge = false;
        readSeq(processPathPairs);
        for (const auto& entry : pairSupport) {
            if (entry.second >= minSupport) {
                pairSupVec.push_back(entry);
            }
        }
        lastSize = pairSupVec.size();
        tbb::parallel_sort(pairSupVec.begin(), pairSupVec.end(), [](const auto& a, const auto& b) {
            return a.second > b.second; 
        });
        // Merge strongest disjoint pairs, then recount support using the updated clusters.
        for (const auto& entry : pairSupVec) {
            if (! marked[entry.first.first] && ! marked[entry.first.second]) {
                unionSets(entry.first.first, entry.first.second);
                marked[entry.first.first] = true;
                marked[entry.first.second] = true;
                foundMerge = true;
                mergedCount++;
            }
        }
        std::cout << "Merged " << mergedCount << " pairs in this iteration." << std::endl;
    }
    pairSupport.clear(); 
}

void findFRs() {
    std::cout << "finding supporting paths" << std::endl;
    readSeq(processPathFRs);
    std::vector<std::pair<uint64_t, uint64_t>> frSupVec;
    for (const auto& entry : frSupport) {
        if (entry.second.size() >= minSupport) {
            frSupVec.push_back(std::make_pair(entry.first, entry.second.size()));
        }
    }
    tbb::parallel_sort(frSupVec.begin(), frSupVec.end(), [](const auto& a, const auto& b) {
        return a.second > b.second; 
    });
    // Index qualifying support spans by path block for the length and variant passes.
    for (const auto& entry : frSupVec) {
        tbb::concurrent_hash_map<uint64_t, std::vector<std::tuple<uint64_t, uint64_t, uint64_t>>>::const_accessor acc;
        if (frSupport.find(acc, entry.first)) {
            for (const auto& supPath : acc->second) {
                uint64_t pathKey = std::get<0>(supPath);
                tbb::concurrent_hash_map<uint64_t, std::vector<std::tuple<uint64_t, uint64_t, uint64_t>>>::accessor pathAcc;
                pathFRsup.insert(pathAcc, pathKey);
                pathAcc->second.push_back(std::make_tuple(entry.first, std::get<1>(supPath), std::get<2>(supPath)));
            }
        }
    }
    uint64_t frNum = 0;
    readSeq(processPathFRLen);
    // Keep only FRs whose mean supporting-span length meets the configured minimum.
    for (const auto& entry : frSupVec) {
        tbb::concurrent_hash_map<uint64_t, uint64_t>::const_accessor acc;
        uint64_t totalLen = 0;
        if (frTotalLen.find(acc, entry.first)) {
            totalLen = acc->second;
        }
        // Compare the accumulated length with minAvgLen times the support count.
        if (totalLen < minAvgLen * entry.second) {
            continue;
        }
        frID[entry.first] = frNum++;
    }
    std::ostringstream oss;
    oss << alpha;
    std::string as = oss.str();
    std::string outputFileName = cuttleFishPrefix + ".ka" + std::to_string(kappa) + ".a" + as + ".ms" + std::to_string(minSupport) + ".ml" + std::to_string(minAvgLen) + ".fasta";
    readSeq(processPathFRVars, false);
    writeFasta(outputFileName);
}

int main(int argc, char* argv[]) {
    try {
        if (argc != 6) {
            std::cerr << "Error: Incorrect number of arguments.\n";
            std::cerr << "Expected 5 arguments: <kappa> <alpha> <minSup> <minAvgLen> <cuttleFishPrefix>\n";
            std::cerr << "Example usage: findfrs3 1 0.75 20 200 /path/to/cuttlefish/prefix\n";
            return 1;
        }
        kappa = parsePositiveInt(argv[1], "kappa");
        alpha = parseAlpha(argv[2]);
        minSupport = parsePositiveInt(argv[3], "minimum support");
        minAvgLen = parsePositiveInt(argv[4], "minimum average length");
        cuttleFishPrefix = argv[5];
        if (cuttleFishPrefix.empty()) {
            throw std::invalid_argument("CuttleFish prefix cannot be empty");
        }
        std::cout << "Parameters: kappa = " << kappa << ", alpha = " << alpha
                  << ", minSupport = " << minSupport
                  << ", minAvgLen = " << minAvgLen << std::endl;
        std::cout << "CuttleFish prefix: " << cuttleFishPrefix << std::endl;

        nThreads = std::thread::hardware_concurrency();
        if (nThreads == 0) {
            std::cout << "The value is not computable, defaulting to 2.\n";
            nThreads = 2;
        } else {
            std::cout << nThreads << " concurrent threads are supported.\n";
        }

        readSeg();
        clusterNodes();
        findFRs();
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << std::endl;
        return 1;
    }

    return 0;
}
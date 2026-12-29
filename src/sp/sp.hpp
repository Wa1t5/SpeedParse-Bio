#include <fstream>
#include <string>
#include <vector>
#include <string_view>
#include <charconv>
#include <filesystem>
#include <optional>
#include <span>

#include "../../deps/csv.hpp"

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

namespace SP {
    class Feature {
    public:
        std::string_view SeqID;
        std::string_view Source;
        std::string_view Type;
        int64_t Start = 0;
        int64_t End = 0;
        float Score = 0.0f;
        char Strand = '.';
        int Phase = -1;
        std::string_view Attributes;
    };

    class GFFData  {
    private:
        std::string mData;
        std::vector<Feature> mFeatures;
    public:
        const std::vector<Feature>& features() const { return mFeatures; };

        GFFData(std::string path) {
            auto file_size = std::filesystem::file_size(path);
            mData.resize(file_size);
            std::ifstream(path.data(), std::ios::binary).read(mData.data(), file_size);

            std::string_view sv = mData;
            std::string_view line;
            
            while (getline_sv(sv, line)) {
                std::string_view cols[9];
                
                Feature tmp;

                if (line[0] == '#') continue;
                
                for (int i = 0; i < 9; i++) {
                    getline_sv(line, cols[i], '\t');
                }
                
                tmp.SeqID = cols[0];
                tmp.Source = cols[1];
                tmp.Type = cols[2];
                std::from_chars(cols[3].data(), cols[3].data() + cols[3].size(), tmp.Start);
                std::from_chars(cols[4].data(), cols[4].data() + cols[4].size(), tmp.End);
                std::from_chars(cols[5].data(), cols[5].data() + cols[5].size(), tmp.Score);
                tmp.Strand = cols[6][0];
                std::from_chars(cols[7].data(), cols[7].data() + cols[7].size(), tmp.Phase);
                tmp.Attributes = cols[8];

                mFeatures.push_back(tmp);
            }
        };

        std::vector<Feature> getFeaturesOfType(std::span<const std::string> featureTypes) {
            std::vector<Feature> tmp;

            for (auto i = 0; i < mFeatures.size(); i++) {
                for (auto j = 0; j < featureTypes.size(); j++) {
                    if (mFeatures[i].Type == featureTypes[j]) {
                        tmp.push_back(mFeatures[i]);
                        break;
                    }
                }
            }
            return tmp;
        }
    };
    std::string_view getAttribute(const Feature& feature, std::string_view attribute) {
        return getmatch_sv(feature.Attributes, attribute, ';').value_or("");
    }

    void exportCSV(const GFFData& gff_data) {
        std::ofstream nodes("import-nodes.csv");
        std::ofstream relationships("import-relationships.csv");
        
        std::println(nodes, "id:ID(Node),typeName,seqID,source,start:int,end:int,score:float,strand,phase:int,attributes,:LABEL");
        std::println(relationships, ":START_ID(Node),:END_ID(Node),:TYPE");

        auto nodes_writer = csv::make_csv_writer(nodes);
        auto relationships_writer = csv::make_csv_writer(relationships);
        std::unordered_set<size_t> seenIDs;

        for (const auto& feature : gff_data.features()) {
            std::string ID;

            if (feature.Type == "region") ID = feature.SeqID;
            else ID = std::format("{}:{}", feature.SeqID, getAttribute(feature, "ID="));

            auto hash = std::hash<std::string>{}(ID);
            if (seenIDs.contains(hash) || getAttribute(feature, "ID=") == "")  ID = std::format("{}:{}:{}-{}", feature.SeqID, feature.Attributes, feature.Start, feature.End);
            seenIDs.insert(hash);

            
            std::string link_type = (getAttribute(feature, "Parent=") == "") ? "HAS_FEATURE" : "CONTAINS";
    
            nodes_writer << std::make_tuple(ID, feature.Type, feature.SeqID, feature.Source, feature.Start, feature.End, feature.Score, feature.Strand, feature.Phase, feature.Attributes, feature.Type);
            
            
            if (feature.Type != "region") {
                std::string_view parent = getAttribute(feature, "Parent=");

                if (!parent.empty()) {
                    for (auto p : std::views::split(parent, ',')) {
                        relationships_writer << std::make_tuple(std::format("{}:{}", feature.SeqID, std::string_view(p)), ID, link_type);
                    }
                }
                else relationships_writer << std::make_tuple(feature.SeqID, ID, link_type);
            }
        }
        /*
            // Mental Model
            - genome(seqid):   
                gene -> transcript -> exon(ends here if non coding) -> CDS + intron(removed unless splicing)
                other types


    
            // id = SeqID:ID (default) SeqID:start-end:attributes (if we dont have ID) SeqID (if type=region)
            // finalResult = the final product of the gene, it can be the gene itself, transcript_id

            * import-nodes.csv
            id:ID(Node), typeName, seqID, source, start:int, end:int, score:float, strand, phase:int, attributes,:LABEL
    

        
            * import-relationships.csv
            :START_ID(Node), :END_ID(Node), :TYPE
        */
    }
}
#include "common.hpp"
#include "ai_boundary.hpp"

#ifndef ALIGNMENT_UTILITIES
#define ALIGNMENT_UTILITIES

namespace alignment_utilities {

using namespace std;

namespace ai_maintained {

using UserInputError = ::ai_maintained::UserInputError;

// AI-maintained implementation of alignment parsing.
// External file / user data problems are reported via ai_maintained::UserInputError
// and converted by ai_boundary::invoke in the delegating wrapper.
class AlignmentParser : common::LogInfo {
    bool isFasta = false, isFastaList = false, isPhylip = false;
    bool formatAmbiguity = false, formatNA = false;
    bool ambiguitySecond = true;

    queue<string> fastaQueue;
    string bufferName, bufferSeq, nextLine;
    size_t length = 0;
    int phylipNspecies = 0;
    bool firstFastaSeq = false;
    ifstream fin;
    vector<char> file_buffer;
    bool bufferConfigured = false;
    char NA[256] = {};

    static size_t constexpr BUFFER_SIZE = 1024 * 1024 * 64;

public:
    AlignmentParser(string fileName, int verbose = common::LogInfo::DEFAULT_VERBOSE, string fileFormat = "auto", string seqFormat = "NA"): LogInfo(verbose), file_buffer(BUFFER_SIZE) {
        ifstream ftemp(fileName);
        if (!ftemp.is_open()) {
            throw UserInputError("Unable to open input file '" + fileName + "'!");
        }
        string temp;
        while (getline(ftemp, temp)) {
            while (!temp.empty() && (temp.back() == '\r' || temp.back() == ' ' || temp.back() == '\t')) temp.pop_back();
            if (!temp.empty()) break;
        }
        if (temp.empty()) {
            throw UserInputError("Input file path '" + fileName + "' seems empty!");
        }
        if (fileFormat == "phylip" || (fileFormat == "auto" && seemsPhylip(temp))) initPhylip(fileName);
        else if (fileFormat == "fasta" || (fileFormat == "auto" && seemsFasta(temp))) initFasta(fileName);
        else initFastaList(fileName);
        if (seqFormat == "ambiguity") formatAmbiguity = true;
        else formatNA = true;

        for (size_t i : std::views::iota(0, 256)) NA[i] = '-';
        NA['A'] = NA['a'] = 'A';
        NA['C'] = NA['c'] = 'C';
        NA['G'] = NA['g'] = 'G';
        NA['T'] = NA['t'] = NA['U'] = NA['u'] = 'T';
    }

    bool nextAlignment() {
        ambiguitySecond = true;
        if (isFasta) return nextAlignmentFasta();
        else if (isPhylip) return nextAlignmentPhylip();
        else return false;
    }

    size_t getLength() {
        return length;
    }

    bool nextSeq() {
        if (formatAmbiguity) {
            ambiguitySecond = (!ambiguitySecond);
            if (ambiguitySecond) return true;
        }

        if (isFasta) return nextSeqFasta();
        else if (isPhylip) return nextSeqPhylip();
        else return false;
    }

    string getName(){
		size_t len = bufferName.length();
        if (len > 0 && bufferName[len - 1] == '\r') {
            bufferName = bufferName.substr(0, len - 1);
            LogInfo vlog(verbose + 1);
			vlog << "Warning: Carriage return (\\r) detected in sequence name '" << bufferName << "'. Removed, but may case bugs elsewhere.\n";
        }
        return bufferName;
    }

    string getSeq() {
		size_t len = bufferSeq.length();
        if (len > 0 && bufferSeq[len - 1] == '\r') {
            bufferSeq = bufferSeq.substr(0, len - 1);
			log() << "Warning: Carriage return (\\r) detected in sequence of '" << bufferName << "'. Removed, but may case bugs elsewhere.\n";
        }
        if (bufferSeq.length() != length) {
            throw UserInputError("Sequence length of " + bufferName + " is not consistent!");
        }
        if (formatNA) return toFormatNA(bufferSeq);
        if (formatAmbiguity) return toAmbiguity(bufferSeq);
        return bufferSeq;
    }

private:
    static bool isFastaHeader(const string& line) {
        size_t i = 0;
        while (i < line.size() && (line[i] == ' ' || line[i] == '\t')) i++;
        return i < line.size() && line[i] == '>';
    }

    static string getFastaName(const string& fasta) {
        size_t i = 0;
        string res;
        while (i < fasta.size() && (fasta[i] == ' ' || fasta[i] == '\t')) i++;
        if (i == fasta.size() || fasta[i] != '>') {
            throw UserInputError("Invalid FASTA header line '" + fasta + "'");
        }
        i++;
        while (i < fasta.size() && (fasta[i] == ' ' || fasta[i] == '\t')) i++;
        while (i < fasta.size() && fasta[i] != ' ' && fasta[i] != '\t' && fasta[i] != '\r') {
            res += fasta[i];
            i++;
        }
        if (res.size() == 0) {
            throw UserInputError("Invalid FASTA header line '" + fasta + "' (empty sequence name)");
        }
        return res;
    }

    static string removeSpace(string& seq) {
        string res = std::move(seq);
        size_t i = 0;
        for (char c : res) {
            if (c != ' ' && c != '\t' && c != '\r') res[i++] = c;
        }
        res.resize(i);
        return res;
    }

    static bool seemsPhylip(const string& line) {
        size_t i = 0;
        while (i < line.length() && (line[i] == ' ' || line[i] == '\t' || line[i] == '\r')) i++;
        if (i == line.length() || line[i] < '0' || line[i] > '9') return false;
        while (i < line.length() && line[i] >= '0' && line[i] <= '9') i++;
        if (i == line.length() || (line[i] != ' ' && line[i] != '\t')) return false;
        while (i < line.length() && (line[i] == ' ' || line[i] == '\t')) i++;
        if (i == line.length() || line[i] < '0' || line[i] > '9') return false;
        while (i < line.length() && line[i] >= '0' && line[i] <= '9') i++;
        while (i < line.length() && (line[i] == ' ' || line[i] == '\t' || line[i] == '\r')) i++;
        return i == line.length();
    }

    static bool seemsFasta(const string& line) {
        return isFastaHeader(line);
    }

    void initPhylip(const string& fileName) {
        isPhylip = true;
        if (!bufferConfigured) {
            fin.rdbuf()->pubsetbuf(file_buffer.data(), BUFFER_SIZE);
            bufferConfigured = true;
        }
        fin.open(fileName);
        if (!fin.is_open()) {
            throw UserInputError("Unable to open PHYLIP file '" + fileName + "'!");
        }
    }

    void initFasta(const string& fileName) {
        isFasta = true;
        fastaQueue.push(fileName);
    }

    void initFastaList(const string& fileName) {
        isFasta = true;
        ifstream ftemp(fileName);
        string temp;
        while (getline(ftemp, temp)) {
            size_t b = 0, e = temp.size();
            while (b < e && (temp[b] == ' ' || temp[b] == '\t' || temp[b] == '\r')) b++;
            while (e > b && (temp[e - 1] == ' ' || temp[e - 1] == '\t' || temp[e - 1] == '\r')) e--;
            if (e > b) fastaQueue.push(temp.substr(b, e - b));
        }
    }

    bool parseSeqFasta() {
        bufferName = "";
        bufferSeq = "";
        string line;
        if (nextLine.length()) {
            line = nextLine;
            nextLine = "";
        }
        else {
            bool found = false;
            while (getline(fin, line)) {
                if (line.find_first_not_of(" \t\r") != string::npos) {
                    found = true;
                    break;
                }
            }
            if (!found) return false;
        }

        bufferName = getFastaName(line);
        while (getline(fin, line)) {
            if (isFastaHeader(line)) {
                nextLine = line;
                break;
            }
            bufferSeq += removeSpace(line);
        }

        return true;
    }

    bool nextAlignmentFasta() {
        if (fastaQueue.empty()) return false;
        string fileName = fastaQueue.front();
        fastaQueue.pop();
        log() << "Processing " << fileName << " ... \n";
        fin.close();
        if (!bufferConfigured) {
            fin.rdbuf()->pubsetbuf(file_buffer.data(), BUFFER_SIZE);
            bufferConfigured = true;
        }
        fin.open(fileName);
        if (!fin.is_open()) {
            throw UserInputError("Unable to open FASTA file '" + fileName + "'!");
        }
        if (!parseSeqFasta()) {
            throw UserInputError("FASTA file '" + fileName + "' is empty!");
        }
        length = bufferSeq.size();
        firstFastaSeq = true;
        return true;
    }

    bool nextSeqFasta() {
        if (firstFastaSeq) {
            firstFastaSeq = false;
            return true;
        }
        return parseSeqFasta();
    }

    bool nextAlignmentPhylip() {
        if (!(fin >> phylipNspecies)) return false;
        fin >> length;
        log() << "Reading alignment of " << phylipNspecies << " species of length " << length << " ...\n";
        return true;
    }

    bool nextSeqPhylip() {
        if (phylipNspecies == 0) return false;
        phylipNspecies--;
        if (!(fin >> bufferName)) return false;
        bufferSeq.clear();
        string chunk;
        while (bufferSeq.size() < length && (fin >> chunk)) {
            bufferSeq += removeSpace(chunk);
        }
        return true;
    }

    string toFormatNA(string& seq) {  
        string res = std::move(seq);
        for (char &c : res) c = NA[(unsigned char) c];
        return res;
    }

    string toAmbiguity(const string& seq) {
        string res;
        res.reserve(seq.size());
        if (!ambiguitySecond) {
            for (char c : seq) {
                switch (c) {
                case 'A': case 'a': case 'M': case 'm': case 'R': case 'r': case 'W': case 'w': res += 'A'; break;
                case 'C': case 'c': case 'S': case 's': case 'Y': case 'y': res += 'C'; break;
                case 'G': case 'g': case 'K': case 'k': res += 'G'; break;
                case 'T': case 't': case 'U': case 'u': res += 'T'; break;
                default: res += '-';
                }
            }
        }
        else {
            for (char c : seq) {
                switch (c) {
                case 'A': case 'a': res += 'A'; break;
                case 'C': case 'c': case 'M': case 'm': res += 'C'; break;
                case 'G': case 'g': case 'R': case 'r': case 'S': case 's': res += 'G'; break;
                case 'T': case 't': case 'U': case 'u': case 'W': case 'w': case 'Y': case 'y': case 'K': case 'k': res += 'T'; break;
                default: res += '-';
                }
            }
        }
        return res;
    }
};

} // namespace ai_maintained

ChangeLog logAlignmentParser("AlignmentParser",
    "2026-02-13", "Chao Zhang", "Speeding up preprocess", "patch",
    "2026-06-25", "Chao Zhang", "Fix buffer bug", "patch",
    "2026-12-29", "Chao Zhang", "Fix phylip whitespace parsing and fasta tab names", "patch",
    "2026-12-29", "Chao Zhang", "Configure read buffer before opening file and reserve ambiguity buffer", "patch",
    "2026-12-30", "Chao Zhang", "Handle CRLF and blank lines in PHYLIP/FASTA/list input, add file open checks", "patch",
    "2026-12-31", "Chao Zhang", "Split AlignmentParser into a delegating wrapper and ai_maintained implementation", "patch",
    "2026-12-31", "Chao Zhang", "Fix namespace typo aligment_utilities -> alignment_utilities", "patch");

// Human-owned delegating facade. Contains no parsing logic: every call is forwarded
// to ai_maintained::AlignmentParser through ai_boundary::invoke, which turns
// ai_maintained exceptions (UserInputError / CallerInputError / ContractError) into
// diagnostics and exit codes.
class AlignmentParser {
    ai_maintained::AlignmentParser parser;

    static ai_maintained::AlignmentParser makeImpl(string const& fileName, int verbose, string const& fileFormat, string const& seqFormat) {
        return ai_boundary::invoke("AlignmentParser::AlignmentParser", [&] {
            return ai_maintained::AlignmentParser(fileName, verbose, fileFormat, seqFormat);
        }, ai_boundary::NoopHook{}, ai_boundary::NoopHook{}, fileName);
    }

public:
    AlignmentParser(string fileName, int verbose = common::LogInfo::DEFAULT_VERBOSE, string fileFormat = "auto", string seqFormat = "NA")
        : parser(makeImpl(fileName, verbose, fileFormat, seqFormat)) {}

    bool nextAlignment() { return ai_boundary::invoke("AlignmentParser::nextAlignment", [this] { return parser.nextAlignment(); }); }
    size_t getLength() { return ai_boundary::invoke("AlignmentParser::getLength", [this] { return parser.getLength(); }); }
    bool nextSeq() { return ai_boundary::invoke("AlignmentParser::nextSeq", [this] { return parser.nextSeq(); }); }
    string getName() { return ai_boundary::invoke("AlignmentParser::getName", [this] { return parser.getName(); }); }
    string getSeq() { return ai_boundary::invoke("AlignmentParser::getSeq", [this] { return parser.getSeq(); }); }
};

} // namespace alignment_utilities

#endif

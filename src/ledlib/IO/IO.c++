/* GLoBES -- General LOng Baseline Experiment Simulator
 * (C) 2002 - 2007,  The GLoBES Team
 *
 * GLoBES is mainly intended for academic purposes. Proper
 * credit must be given if you use GLoBES or parts of it. Please
 * read the section 'Credit' in the README file.
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */

#include "IO.h++"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace LED::IO {

bool Output::create_directory_if_needed(const std::string& filepath) const {
    try {
        std::filesystem::path path(filepath);
        auto parent_path = path.parent_path();
        if (!parent_path.empty() && !std::filesystem::exists(parent_path)) {
            return std::filesystem::create_directories(parent_path);
        }
        return true;
    } catch (const std::exception& e) {
        std::cerr << "Error creating directory: " << e.what() << std::endl;
        return false;
    }
}

void Output::SetDelimiter(std::string delimiter) {
    if (delimiter.empty()) {
        fDelimiter = " ";
        return;
    }

    fDelimiter = std::move(delimiter);
}

void Output::SetPrecision(const int precision) {
    fPrecision = (precision > 0 ? precision : 6);
}

void Output::SetScientific(const bool enabled) {
    fUseScientific = enabled;
}

std::string Output::format_value(const double value) const {
    std::ostringstream out;
    out << std::setprecision(fPrecision);
    if (fUseScientific) {
        out << std::scientific;
    }
    out << value;
    return out.str();
}

bool Output::write_line(const std::string_view line) {
    if (fOutputFilePath.empty()) {
        std::cout << line << '\n';
        return true;
    }

    std::ofstream f(fOutputFilePath, std::ios::app);
    if (!f.is_open()) {
        std::cerr << "File cannot be opened: " << fOutputFilePath << std::endl;
        fOutputFilePath.clear();
        return false;
    }

    f << line << '\n';
    return true;
}

void Output::InitOutput(const std::string& filename, const std::string_view headline) {
    fOutputFilePath = filename;

    if (fOutputFilePath.empty()) {
        std::cout << headline;
    } else {
        if (!create_directory_if_needed(fOutputFilePath)) {
            std::cerr << "Failed to create directory for: " << fOutputFilePath << std::endl;
            fOutputFilePath.clear();
            return;
        }

        std::ofstream f(fOutputFilePath);
        if (!f.is_open()) {
            std::cerr << "File cannot be opened: " << fOutputFilePath << std::endl;
            fOutputFilePath.clear();
        } else {
            f << headline;
        }
    }
}

void Output::AddToOutput(const double n1, const double n2, const double n3) {
    AddRow({n1, n2, n3});
}

void Output::AddToOutput2(const double n1, const double n2) {
    AddRow({n1, n2});
}

void Output::AddRow(const std::initializer_list<double> values) {
    AddRow(std::vector<double>(values));
}

void Output::AddRow(const std::vector<double>& values) {
    if (values.empty()) {
        write_line("");
        return;
    }

    std::ostringstream line;
    for (size_t i = 0; i < values.size(); ++i) {
        if (i > 0) {
            line << fDelimiter;
        }
        line << format_value(values[i]);
    }

    write_line(line.str());
}

void Output::AddComment(const std::string_view comment) {
    if (comment.empty()) {
        write_line("#");
        return;
    }

    if (comment.front() == '#') {
        write_line(comment);
        return;
    }

    std::string line = "# ";
    line += comment;
    write_line(line);
}

}  // namespace LED::IO

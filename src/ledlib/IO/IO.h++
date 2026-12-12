#pragma once

#include <initializer_list>
#include <string>
#include <string_view>
#include <vector>

namespace LED::IO {

class Output {

public:
    /// Write to a file when `filename` is provided; otherwise write to stdout.
    void InitOutput(const std::string& filename, std::string_view headline = {});

    /// Add one row containing three values.
    void AddToOutput(const double n1, const double n2, const double n3);

    /// Add one row containing two values.
    void AddToOutput2(const double n1, const double n2);

    /// Add one data row with a dynamic number of columns.
    void AddRow(std::initializer_list<double> values);
    void AddRow(const std::vector<double>& values);

    /// Add a comment line prefixed with `#`.
    void AddComment(std::string_view comment);

    /// Set the output delimiter used between values.
    void SetDelimiter(std::string delimiter);
    /// Set the numeric precision used by floating-point output.
    void SetPrecision(int precision);
    /// Enable or disable scientific notation.
    void SetScientific(bool enabled);

private:
    bool create_directory_if_needed(const std::string& filepath) const;
    bool write_line(std::string_view line);
    std::string format_value(double value) const;

    std::string fOutputFilePath;
    std::string fDelimiter = " ";
    int fPrecision = 6;
    bool fUseScientific = false;
};

}  // namespace LED::IO
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/String.h"

#include <iostream>

using namespace WireCell;
using namespace std;

using WireCell::String::format;

int main()
{
    int value = 42;
    std::string omg = "omg";
    const double number = 6.9;

    cerr << String::format("something") << endl;
    // cerr << String::format("no percent", value) << endl;
    cerr << String::format("value=%d", value) << endl;
    cerr << String::format("value=%d, omg=\"%s\", number=%f", value, omg, number) << endl;

    try {
        THROW(ValueError() << errmsg{String::format("some error with value=%d msg=\"%s\"", value, omg)});
    }
    catch (ValueError& e) {
        cerr << "Caught:\n";
        cerr << e.what() << "\n";
    }
}

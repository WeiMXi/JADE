# Download data/inputs/leakage.root if missing and verify its SHA-256 digest.
if(NOT DEFINED URL OR NOT DEFINED DEST OR NOT DEFINED EXPECTED_SHA256)
    message(FATAL_ERROR "FetchLeakage.cmake requires -DURL=..., -DDEST=..., and -DEXPECTED_SHA256=...")
endif()

if(EXISTS "${DEST}")
    file(SHA256 "${DEST}" _actual_sha256)
    if(_actual_sha256 STREQUAL "${EXPECTED_SHA256}")
        message(STATUS "Verified existing ${DEST}")
        return()
    endif()
    message(FATAL_ERROR
        "Existing ${DEST} has unexpected SHA-256:\n"
        "  expected: ${EXPECTED_SHA256}\n"
        "  actual:   ${_actual_sha256}\n"
        "Remove or replace the file, or reconfigure with -DDDSCAN_FETCH_LEAKAGE=OFF.")
endif()

get_filename_component(_dest_dir "${DEST}" DIRECTORY)
file(MAKE_DIRECTORY "${_dest_dir}")
set(_tmp "${DEST}.tmp")
file(REMOVE "${_tmp}")

message(STATUS "Downloading ${URL} -> ${DEST}")
file(DOWNLOAD "${URL}" "${_tmp}"
    EXPECTED_HASH "SHA256=${EXPECTED_SHA256}"
    SHOW_PROGRESS
    TLS_VERIFY ON
    STATUS _dl_status
)

list(GET _dl_status 0 _dl_code)
list(GET _dl_status 1 _dl_msg)
if(NOT _dl_code EQUAL 0)
    file(REMOVE "${_tmp}")
    message(FATAL_ERROR
        "Failed to download ${URL} (status ${_dl_code}: ${_dl_msg}).\n"
        "If building offline or while the release is private, place leakage.root at:\n"
        "  ${DEST}\n"
        "or reconfigure with -DDDSCAN_FETCH_LEAKAGE=OFF.")
endif()

file(RENAME "${_tmp}" "${DEST}")
message(STATUS "Downloaded and verified ${DEST}")

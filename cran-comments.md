## Test environments

* local Windows 11, R 4.6.2
* devtools::check_win_devel()
* devtools::check_win_release()
* devtools::check_win_oldrelease()
* rhub::rhub_check [VM] linux          R-* (any version)
* rhub::rhub_check [VM] m1-san         R-* (any version)
* rhub::rhub_check [VM] macos-arm64    R-* (any version) 
* rhub::rhub_check [VM] windows        R-* (any version)
* GitHub actions, windows-latest (release)
* GitHub actions, macOS-latest (release)
* GitHub actions, ubuntu-20.04 (release)
* GitHub actions, ubuntu-20.04 (devel)

## R CMD check results

0 errors | 0 warnings | 1 note

* GNU make is a SystemRequirements.

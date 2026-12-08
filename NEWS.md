# staggered 1.3

* Retain the event-study handling from PR #23 and fix vector requests that leave only one supported event time, including its eventTime label.
* Use the supported Eigen 5 SVD interface while retaining compatibility with older RcppEigen versions and the existing numerical rank rule.

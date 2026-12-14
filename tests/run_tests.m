% Run all tests. Takes about a minute. Use from any folder.
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', 'setup_paths.m'));
results = runtests(here);
disp(table(results));
assert(all([results.Passed]), 'Some tests failed.');

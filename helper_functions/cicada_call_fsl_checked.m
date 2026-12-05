function cicada_call_fsl_checked(command)
% Mandatory stage-2 FSL commands must not return success to a batch on error.
[status, msg] = call_fsl(command);
assert(status == 0, 'CICADA:FSLFailure', ...
    'FSL command failed (%d): %s\n%s', status, command, msg);
end

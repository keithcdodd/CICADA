function hash = cicada_group_gzip_payload_sha256(path)
% CICADA_GROUP_GZIP_PAYLOAD_SHA256 Streaming SHA-256 of decompressed gzip.
% Reads full uncompressed NIfTI header + voxels byte-for-byte, avoiding
% gzip header timestamp/filename/OS and compressor-representation changes.
% Does NOT permit any change to the actual decompressed image bytes.
% Used only for regenerated Group BOLD dependencies, not archived outputs.
path=char(string(path));
assert(isfile(path) && endsWith(path,'.gz'), ...
    'Expected an existing gzip file: %s',path);
md=javaMethod('getInstance','java.security.MessageDigest','SHA-256');
raw=javaObject('java.io.FileInputStream',path);
try
    compressed=javaObject('java.util.zip.GZIPInputStream',raw,65536);
catch ME
    raw.close();
    rethrow(ME);
end
stream=javaObject('java.security.DigestInputStream',compressed,md);
cleanup=onCleanup(@()stream.close()); %#ok<NASGU>
buffer=zeros(1,65536,'int8');
while true
    n=stream.read(buffer,0,numel(buffer));
    if n<0,break;end
end
bytes=typecast(int8(md.digest()),'uint8');
hash=lower(reshape(dec2hex(bytes,2).',1,[]));
end

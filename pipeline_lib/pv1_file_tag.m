function tag = pv1_file_tag(file)
% PV1_FILE_TAG  First 8 hexadecimal characters of the MD5 checksum of a file.
% Used to name the model cache folder after the trial data the models were
% fitted to, so that a cached fit is only ever reused with the same data.
fid = fopen(file, 'r');
bytes = fread(fid, Inf, '*uint8');
fclose(fid);
md = java.security.MessageDigest.getInstance('MD5');
h = typecast(md.digest(bytes), 'uint8');
tag = lower(reshape(dec2hex(h(1:4))', 1, []));
end

function finalVideoPath = function_img_to_video(input_folder, file_pattern, output_name, fps, codec, cleanup)
%PNG_FOLDER_TO_VIDEO Encode PNG frames into a video, save to a sibling folder, optionally delete frames.
%
% finalVideoPath = png_folder_to_video(input_folder, file_pattern, output_name, fps, codec, cleanup, sibling_folder_name)
%
% Args:
%   input_folder        : folder containing PNG frames (e.g., frames_dir)
%   file_pattern        : wildcard for frames (e.g., 'frame_*.png')
%   output_name         : video base name (no extension)
%   fps                 : frames per second (e.g., 30)
%   codec               : 'mp4' (H.264) or 'mjpeg' (Motion JPEG AVI)
%   cleanup             : true/false, delete input_folder after success (default: true)
%   sibling_folder_name : name of sibling folder to place the video into
%                         default = [basename(input_folder) '_video']
%
% Returns:
%   finalVideoPath      : full path to the saved video (in sibling folder)

[parentDir, framesName] = fileparts(input_folder);

if nargin < 6 || isempty(cleanup), cleanup = true; end

% --- gather frames
files = dir(fullfile(input_folder, file_pattern));
if isempty(files), error('No PNGs matching "%s" in %s', file_pattern, input_folder); end
[~, idx] = sort({files.name}); files = files(idx);
N = numel(files);

% --- inspect first frame
first = imread(fullfile(input_folder, files(1).name));
[h,w,~] = size(first);
padRow = mod(16 - mod(h,16), 16);
padCol = mod(16 - mod(w,16), 16);
if padRow || padCol
    fprintf('Padding each frame by (+%d rows, +%d cols) to reach %%16.\n', padRow, padCol);
end

% --- writer
switch lower(codec)
    case 'mp4'
        ext = '.mp4';
        vid = VideoWriter(fullfile(parentDir, [output_name ext]), 'MPEG-4');
        vid.FrameRate = fps;
    case 'mjpeg'
        ext = '.avi';
        vid = VideoWriter(fullfile(parentDir, [output_name ext]), 'Motion JPEG AVI');
        vid.FrameRate = fps; vid.Quality = 95;
    otherwise
        error('Unknown codec "%s". Use "mp4" or "mjpeg".', codec);
end
open(vid);
fprintf('Writing %d frames → %s (%.1f fps, codec=%s)\n', N, [output_name ext], fps, codec);

% --- encode
for k = 1:N
    img = imread(fullfile(input_folder, files(k).name));
    if size(img,3)==1, img = repmat(img,1,1,3); end
    if ~isa(img,'uint8'), img = im2uint8(img); end
    if padRow || padCol, img = padarray(img, [padRow padCol 0], 0, 'post'); end
    writeVideo(vid, img);
    if mod(k,20)==0 || k==N, fprintf('  Frame %d / %d\n', k, N); end
end
close(vid);
tmpVideoPath = vid.Filename;
fprintf('Video created: %s\n', tmpVideoPath);

% --- optionally delete frames folder
if cleanup
    [ok,msg] = rmdir(input_folder, 's');
    if ~ok
        warning('Failed to remove frames folder %s: %s', input_folder, msg);
    else
        fprintf('Removed frames folder: %s\n', input_folder);
    end
end
end
function safe_export_figure(figure_handle, output_path, resolution)
%SAFE_EXPORT_FIGURE Export reliably on MATLAB R2024a with tiled colorbars.
% print() avoids the transient MarkedDirty listener warning that can occur
% with exportgraphics and multiple axes-specific colormaps/colorbars.

drawnow;
output_directory = fileparts(output_path);
if ~exist(output_directory, 'dir')
    mkdir(output_directory);
end
set(figure_handle, 'PaperPositionMode', 'auto');
print(figure_handle, output_path, '-dpng', sprintf('-r%d', resolution));
end


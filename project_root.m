function root = project_root()
    %PROJECT_ROOT Absolute path of the repository root folder.
    root = fileparts(mfilename("fullpath"));
end

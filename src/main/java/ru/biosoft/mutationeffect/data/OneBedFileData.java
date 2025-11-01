package ru.biosoft.mutationeffect.data;

import java.io.File;

import ru.biosoft.mutationeffect.AppContext;

public abstract class OneBedFileData extends Data {
	
	protected abstract String getName();
	
	File file;
	String originalChrDatabase;
	AppContext context;
	public void init(AppContext appContext) throws Exception
	{
		this.context = appContext;
		String fileName = appContext.config.dataFolderConfig.get(getName());
		this.file = new File(appContext.config.dataFolder, fileName);
		this.originalChrDatabase = appContext.config.dataFolderConfig.get(getName()+".chrom_naming");
	}

	public BedFile data;
	public void load() throws Exception
	{
		data = BedFile.load(file, originalChrDatabase, context);
	}

}
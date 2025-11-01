package ru.biosoft.mutationeffect.data.autopvs1;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.HashMap;
import java.util.Map;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.data.Data;

public class PVS1Levels extends Data {
	File file;
	public void init(AppContext appContext) throws Exception
	{
		String fileName = appContext.config.dataFolderConfig.get("pvs1_levels");
		this.file = new File(appContext.config.dataFolder, fileName);
	}

	public Map<String, String> gene2Level;
	public void load() throws IOException
	{
		gene2Level = new HashMap<>();
		BufferedReader reader = new BufferedReader(new FileReader(file));
		String line;
		while((line = reader.readLine()) != null) {
			String[] parts = line.split("\t");
			String geneName = parts[0];
			String level = parts[1];//What is L1E,L2E,L3E ???
			if(parts.length > 2)
				throw new IllegalArgumentException();
			gene2Level.put(geneName, level);
		}
		reader.close();
	}

}

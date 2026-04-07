package ru.biosoft.mutationeffect;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.Map;

//Paths to the data files and so on shipped with the application. Not a user parameters.
public class Config {
	
	public String installFolder;
	
	
	public String dataFolder;
	public Map<String, String> dataFolderConfig;
	
	void initDefault() throws IOException
	{
		if(installFolder == null)
			installFolder = System.getProperty("APP_PATH", ".");//passed with java -DAPP_PATH=...
		if(dataFolder == null)
			dataFolder = new File(installFolder, "data").getAbsolutePath();
		parseDataFolderConfig();
	}
	
	public void downloadMissingFiles(AppContext context) throws IOException {
		for(String name : dataFolderConfig.keySet())
			if(name.endsWith(".url"))
			{
				
				String baseName = name.substring(0, name.length()-".url".length());
				String fileName = dataFolderConfig.get(baseName);
				if(fileName == null)
					continue;
				Path file = Paths.get(dataFolder, fileName);
				if(Files.exists(file))
					continue;
				String urlStr = dataFolderConfig.get(name);
				context.getLogger().info("Fetching " + fileName + " from " + urlStr);
				URL url = new URL(urlStr);
				try(InputStream is = url.openStream())
				{
					Files.copy(is, file);
				}
			}
	}

	private void parseDataFolderConfig() throws IOException {
		File configFile = new File(dataFolder, "config");
		dataFolderConfig = new HashMap<>();
		try(BufferedReader reader = new BufferedReader(new InputStreamReader(new FileInputStream(configFile), StandardCharsets.UTF_8)))
		{
			String line;
			while((line = reader.readLine()) != null) {
				if(line.startsWith("#"))
					continue;
				String[] parts = line.split("=",2);
				if(parts.length != 2)
					throw new IllegalArgumentException();
				dataFolderConfig.put(parts[0], parts[1]);
			}
		}
	}

	void validate() throws IOException
	{
		checkFolder(dataFolder);
	}

	private static void checkFolder(String folder) throws IOException {
		Path path = Paths.get(folder);
		if(!Files.exists(path))
			throw new FileNotFoundException(folder);
		if(!Files.isDirectory(path))
			throw new IOException("Is not a folder: " + folder);
	}
}

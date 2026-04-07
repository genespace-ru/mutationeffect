package ru.biosoft.mutationeffect.data;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import ru.biosoft.mutationeffect.AppContext;

public class ChrAlias extends Data {

	public static class ChrMatching
	{
		String db1, db2;
		Map<String, String> match12 , match21;
		
		void load(File file) throws IOException
		{
			//hg38_ucsc_to_ensembl.txt
			String[] parts = file.getName().split("[_.]");
			db1 = parts[1];
			db2 = parts[3];
			match12 = new HashMap<>();
			match21 = new HashMap<>();
			BufferedReader reader = new BufferedReader(new FileReader(file));
			String line;
			while((line = reader.readLine()) != null)
			{
				String[] lineParts = line.split("\t");
				if(lineParts.length != 2)
					throw new IOException("Unexpected line in file " + file.getAbsolutePath() + ": " + line);
				match12.put(lineParts[0], lineParts[1]);
				match21.put(lineParts[1], lineParts[0]);
			}
			reader.close();
		}
	}
	
	private AppContext context;
	
    private File aliasFolder;
    private List<ChrMatching> matchings = new ArrayList<>();
    
    private File chrFolder;
    private Map<String, Map<String, Integer>> chrSizes = new HashMap<>(); 
	
	@Override
	public void init(AppContext appContext) throws Exception {
		this.context = appContext;
		aliasFolder = new File(appContext.config.dataFolder, "chr_alias");
		chrFolder = new File(appContext.config.dataFolder, "chr");
	}
	
	@Override
	public void load() throws Exception {
		for(File file : chrFolder.listFiles())
			if(file.getName().matches("hg38_.*_chrs.txt"))
			{
				//hg38_ensembl_chrs.txt
				String db = file.getName().split("_")[1];
				Map<String, Integer> chrSizesForDB = loadChrSizes(file);
				chrSizes.put(db, chrSizesForDB);
			}
		
		for(File file : aliasFolder.listFiles())
			if(file.getName().matches("hg38_.*[.]txt"))
			{
				ChrMatching m = new ChrMatching();
				m.load(file);
				matchings.add(m);
			}
	}
	
	
	private Map<String, Integer> loadChrSizes(File file) throws IOException {
		BufferedReader reader = new BufferedReader(new FileReader(file));
		String line;
		Map<String, Integer> res = new LinkedHashMap<>();
		while((line = reader.readLine()) != null)
		{
			String[] parts = line.split("\t");
			String chr = parts[0];
			int length = Integer.parseInt(parts[1]);
			res.put(chr, length);
		}
		reader.close();
		return res;
	}

	//ucsc, refseq, ensembl
	public Set<String> getDatabases() {
		return chrSizes.keySet();
	}
	
	public Map<String, String> getMatching(String dbSource, String dbTarget) {
		for(ChrMatching m : matchings)
			if(m.db1.equals(dbSource) && m.db2.equals(dbTarget))
				return m.match12;
			else if(m.db1.equals(dbTarget) && m.db2.equals(dbSource))
				return m.match21;
		throw new IllegalArgumentException("No chromosome matching between " + dbSource + " and " + dbTarget);
	}
	
	public String convert(String dbSource, String dbTarget, String chr)
	{
		return getMatching(dbSource, dbTarget).get(chr);
	}
	
	//Chromosome naming database (configured in data/config)
	//All chr names will be converted to this database
	public String getMainDatabase()
	{
		return context.config.dataFolderConfig.get("chrom_naming");
	}
	
	
	public Set<String> getChromosomes(String db)
	{
		return chrSizes.get(db).keySet();
	}
	
	public Map<String, Integer> getChromSizes(String db)
	{
		return chrSizes.get(db);
	}
	
	public Set<String> getChromosomes()
	{
		return getChromosomes(getMainDatabase());
	}
	
	public Map<String, Integer> getChromSizes()
	{
		return getChromSizes(getMainDatabase());
	}
	
	public String deduceDatabase(Collection<String> chrs)
	{
		int maxMatches = 0;
		String maxDB = null;
		for(String database : getDatabases())
		{
			Set<String> dbChrs = getChromosomes(database);
			int matches = 0;
			for(String chr : chrs)
				if(dbChrs.contains(chr))
					matches++;
			if(matches > maxMatches)
			{
				maxDB = database;
				maxMatches = matches;
			}
		}
		return maxDB;
	}
}

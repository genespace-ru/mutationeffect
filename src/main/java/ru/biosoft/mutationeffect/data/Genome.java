package ru.biosoft.mutationeffect.data;

import java.io.File;
import java.util.HashMap;
import java.util.Map;

import ru.biosoft.mutationeffect.AppContext;

public class Genome extends Data {

	public File fastaFile;
	public String fastaChrDatabase;
	public AppContext context;
	public void init(AppContext appContext)
	{
		this.context = appContext;
		String fileName = appContext.config.dataFolderConfig.get("genome");
		this.fastaFile = new File(appContext.config.dataFolder, fileName);
		this.fastaChrDatabase = appContext.config.dataFolderConfig.get("genome.chrom_naming");
	}
	
	public Map<String, byte[]> chromosomes;
	
	@Override
	public void load() throws Exception {
		chromosomes = Fasta.loadFasta(fastaFile);
		chromosomes = convertChrNames(chromosomes);
	}
	
	private Map<String, byte[]> convertChrNames(Map<String, byte[]> chromosomes) throws Exception
	{
		ChrAlias naming = Data.getData(ChrAlias.class, context);
		if(naming.getMainDatabase().equals(fastaChrDatabase))
			return chromosomes;
		Map<String, String> matching = naming.getMatching(fastaChrDatabase, naming.getMainDatabase());
		Map<String, byte[]> result = new HashMap<>();
		for(String chr : chromosomes.keySet())
		{
			String newChr = matching.get(chr);
			if(newChr == null)
			{
				context.getLogger().warning("Can not convert " + fastaChrDatabase + " chromosome '" + chr + "' to " + naming.getMainDatabase() + ", will be skipped");
				continue;
			}
			result.put(newChr, chromosomes.get(chr));
		}
		return result;
	}
}

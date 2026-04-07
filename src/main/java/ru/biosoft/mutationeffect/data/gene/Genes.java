package ru.biosoft.mutationeffect.data.gene;

import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.data.ChrAlias;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.rtree.SiteIndex;

public class Genes extends Data {

	private File gtfFile;
	private String gtfChrDatabase;
	private AppContext context;
	private ChrAlias naming;
	
	public List<Transcript> transcripts;
	public List<Gene> genes;
	public Map<String, Transcript> byTranscriptId = new HashMap<>();
	public Map<String, Gene> byGeneId = new HashMap<>();
	
	public SiteIndex<Gene> geneIndex;
	public SiteIndex<Transcript> transcriptIndex;
	
	public void init(AppContext appContext) throws Exception
	{
		this.context = appContext;
		String fileName = appContext.config.dataFolderConfig.get("genes");
		this.gtfFile = new File(appContext.config.dataFolder, fileName);
		this.gtfChrDatabase = appContext.config.dataFolderConfig.get("genes.chrom_naming");
		naming = Data.getData(ChrAlias.class, context);
	}
	
	@Override
	public void load() throws Exception {
		TranscriptsProvider provider = new GTFTranscriptsProvider(gtfFile);
		TranscriptLoader loader = new TranscriptLoader(provider, null);
		transcripts = loader.loadTranscripts(context.getLogger());
		convertChrNames();
		
		for(Transcript t : transcripts)
		{
			byTranscriptId.put(t.getName(), t);
			byGeneId.computeIfAbsent(t.getGeneId(), Gene::new).transcripts.add(t);
		}
		genes = new ArrayList<Gene>( byGeneId.values() );
		
		geneIndex = new SiteIndex<>();
		for(Gene g : genes)
			geneIndex.addSite(g, g.chr, g.location.from, g.location.to);
		geneIndex.build();
		
		transcriptIndex = new SiteIndex<>();
		for(Transcript t : transcripts)
			transcriptIndex.addSite(t, t.chromosome, t.getLocation().from, t.getLocation().to);
		transcriptIndex.build();
	}
	
	private void convertChrNames() throws Exception
	{
		if(naming.getMainDatabase().equals(gtfChrDatabase))
			return;
		Map<String, String> matching = naming.getMatching(gtfChrDatabase, naming.getMainDatabase());
		
		List<Transcript> newList = new ArrayList<>();
		Set<String> missingChrs = new HashSet<>();
		for(Transcript t : transcripts)
		{
			String newChr = matching.get(t.chromosome);
			if(newChr == null)
			{
				missingChrs.add(t.chromosome);
				continue;
			}
			t.chromosome = newChr;
			newList.add(t);
		}
		
		for(String missing : missingChrs)
			context.getLogger().warning("Can not convert " + gtfChrDatabase + " chromosome '" + missing + "' to " + naming.getMainDatabase() + ", will be skipped");
		
		transcripts = newList;
	}
}
